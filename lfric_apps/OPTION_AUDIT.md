# What the port does with each namelist option

Every option of the configuration modules of `lfric_atm` and `gungho_model` (1472 options), beside what the port does with it. The lists of
options, values and uses come from `tools/option_audit.py`; the conclusions were drawn by reading the Fortran's use and the port's.
**The refusals marked "refused now" are NOT BUILT, NOT TESTED** (syntax-checked only).

| port | options | meaning |
|---|---|---|
| used | 1277 | the port reads it. Values it refuses are in the note |
| refused | 71 | matters only together with something the port already refuses by name |
| refused now | 15 | was silently ignored, or silently run as another value; `refuse_ignored_options` in `applications/gungho_model/gungho_model.cpp` stops the run (`smag_l_calc`: `smagorinsky.cpp`) |
| refused now, set by a suite task | 6 | was ignored, and a task of the suite sets the value: see below |
| no effect | 68 | does not change the model's results (output, logging, tiles, segments, code that is not run) |
| derived | 23 | the configuration module works it out from other options |
| not used by the Fortran | 12 | declared, never read |

"used" is weaker than the other classes. For the enumerations and the logicals the port's use was read against the Fortran's. For the
integers, reals and paths the check was by name, with a script: the port reads the option, and the variable it goes to is used somewhere. The
arithmetic it goes into was not compared again.

"The suite" is the 101 `lfric_atm` tasks. Configurations of the suite's `gungho_model` tasks were not made; for those only the reference
cases of this repository were looked at.

## Was ignored, and set by tasks of the suite

Refused by name until they are ported. The port would have been wrong for these tasks had they got past what stopped them before.

| option | task | what the Fortran does | what the port did | what stopped the task before (by reading and the roadmap; not run) |
|---|---|---|---|---|
| `specified_surface:surf_temp_forcing='int_flux'`, `internal_flux_method='uniform'`, `internal_flux_value=5.670367` | camembert_case3_gj1214b-C12 | `surf_temp_forcing_alg` (slow physics, with `l_planet_grey_surface`) sets the surface temperature from the internal flux every step | no call; the surface temperature stays as initialised | the missing spectral file |
| `initialization:ancil_option='idealised'` | camembert_case3_gj1214b-C12 | reads the gas mass mixing ratios (`gas_mmr_ancil_path`) into the radiation's gases | not read; gases with `*_rad_opt='ancil'` keep their initial value | the missing spectral file |
| `initialization:init_option='checkpoint_dump'` | nwp_gal10_da-C12, nwp_gal10_eda-C12, nwp_gal10_eda_jada-C12 | reads the initial state from a checkpoint | runs as `analytic` | `orog_init_option='ancil'` without a start dump ("orography option 'ancil' is not ported"), a message that does not name the cause |

No reference case sets any of these values.

## Refused now

No reference case and none of the 101 suite configurations sets these values (the conditions were evaluated over all of them).

- `cloud:mphys_erosion`: `.true.` with the UM microphysics and not CASIM (the PC2 erosion was left out)
- `convection:llcs_first_outer`: `.true.` with a `cv_scheme` other than `lambert_lewis` (the chosen scheme ran in the first outer iteration too)
- `departure_points:horizontal_method`: any but `ffsl` with a split scheme (ran as `ffsl`)
- `departure_points:vertical_method`: any but `timeaverage` with a split scheme (refused before for `max_vert_cfl_calc` `dep_point` and the semi-Lagrangian weights only)
- `jules_surface:l_point_data`: `.true.` with JULES (ran as `.false.`)
- `mixing:smag_l_calc`: `use_geo` without the UM boundary layer (the refusal compared with `UseGeo`, which is not the option's value, so it never fired; ran as `UseDx`). With the boundary layer it is ported
- `multires_coupling:coarse_aerosol_transport`: `.true.` (aerosol was transported on the prime mesh)
- `multires_coupling:orography_mesh_name`: a mesh other than the prime mesh, with orography
- `orography:n_orog_smooth`: > 0 with the ancillary orography (was not smoothed)
- `orography:w0_multigrid_mapping`: `.true.` for the ancillary orography with coarse nudging or the aerosol mesh (was mapped through W3), and with a multigrid chain (`ancil::map_surface_altitude_to_chain`). Elsewhere it has nothing to act on
- `time:calendar_type`: `d360` with physics (the day of the year, the gas concentrations and the ancillary times were Gregorian)
- `timestepping:spinup_alpha`: `.true.` with `spinup_period` > 0 (ran with the namelist's alpha)
- `timestepping:spinup_period`: `.true.` with `spinup_period` > 0 (ran with the namelist's alpha)
- `transport:broken_w2_projection`: `.true.` without `native_w2_wind_transport` (ran as the Galerkin projection)
- `transport:calculate_detj`: `averaged` with FFSL (ran as `upwind`; the method of lines refused it before)
- `initialization:ancil_option` `fixed`, `updating` and `start_dump` with an analytic start, `initialization:init_option` `fe_start_dump`,
  `specified_surface:internal_flux_method` `non_uniform`.

## How to repeat it

    python3 tools/option_audit.py <lfric_atm working dir>,<gungho_model working dir> --suite <suite configurations> --unnamed

An option in that list without a row here that explains it is a new silent ignore. The suite configurations are made with
`reference/scripts/make_rose_stem_atm_case.py`. The traps of the device boundary layer, the same question for the GPU, are checked by
`tools/bl_device_traps.py`, which `tools/gen_bl_device.py` runs.

## All options

"read in" names the first two port files that name the option together with its group.

### &aerosol

| option | type | port | note | read in |
|---|---|---|---|---|
| aclw_file | character | used |  | aerosol_config_mod.hpp |
| acsw_file | character | used |  | aerosol_config_mod.hpp |
| activation_scheme | enumeration | used |  | atm_physics.cpp |
| anlw_file | character | used |  | aerosol_config_mod.hpp |
| answ_file | character | used |  | aerosol_config_mod.hpp |
| crlw_file | character | used |  | aerosol_config_mod.hpp |
| crsw_file | character | used |  | aerosol_config_mod.hpp |
| easyaerosol_cdnc | logical | used |  | ancil_fill.cpp, ancil.cpp +1 |
| easyaerosol_lw | logical | used |  | atm_physics.cpp, aerosol_config_mod_soc.hpp |
| easyaerosol_sw | logical | used |  | atm_physics.cpp, aerosol_config_mod_soc.hpp |
| emissions | enumeration | used |  | ancil_fill.cpp, checkpoint.cpp +2 |
| glomap_mode | enumeration | used |  | ancil_fill.cpp, start_dump.cpp +8 |
| horiz_d | real | used |  | aerosol_config_mod.hpp |
| l_dust_mp_ageing | logical | used |  | aerosol_config_mod.hpp |
| l_radaer | logical | used |  | checkpoint.cpp, atm_physics.cpp +2 |
| l_ukca_radaer_sustrat | logical | used |  | aerosol_config_mod.hpp |
| marine_pom_ems_scaling | real | used |  | aerosol_config_mod.hpp |
| mode_setup | enumeration | used |  | aerosol_config_mod.hpp |
| murk | logical | used |  | checkpoint.cpp, tracer_transport.cpp +2 |
| murk_lbc | logical | used |  | gungho_model.cpp |
| murk_prognostic | logical | used |  | checkpoint.cpp, ancil.cpp +4 |
| murk_source_scaling | real | used |  | atm_physics.cpp |
| murk_visibility | logical | used |  | bl_extra_diags.cpp |
| n_radaer_step | integer | used |  | checkpoint.cpp, atm_physics.cpp +1 |
| prec_file | character | used |  | aerosol_config_mod.hpp |
| sea_salt_ems_scaling | real | used |  | aerosol_config_mod.hpp |
| sulphuric_strat_climatology | logical | used |  | atm_physics.cpp, aerosol_config_mod_soc.hpp |
| sulphuric_strat_column | real | used |  | strat_aerosol.cpp |
| ukca_mode_seg_size | integer | used |  | aerosol_config_mod.hpp |
| ukca_scale_marine_pom_ems | logical | used |  | aerosol_config_mod.hpp |
| ukca_scale_sea_salt_ems | logical | used |  | aerosol_config_mod.hpp |
| us_am | real | used |  | aerosol_config_mod.hpp |

### &base_mesh

| option | type | port | note | read in |
|---|---|---|---|---|
| f_lat | real | derived | worked out from other options |  |
| f_lat_deg | real | used |  | gungho_model.cpp |
| file_prefix | character | used |  | cderived_mod.hpp, config.cpp |
| fplane | logical | not used by the Fortran |  |  |
| geometry | enumeration | used |  | gungho_model.cpp, cderived_mod.hpp +1 |
| prepartitioned | logical | used |  | config.cpp |
| prime_mesh_name | character | used |  | gungho_model.cpp, config.cpp |
| topology | enumeration | used |  | gungho_model.cpp, config.cpp |

### &blayer

| option | type | port | note | read in |
|---|---|---|---|---|
| a_ent_2 | real | used |  | bl_option_mod.hpp |
| a_ent_shr | real | used |  | bl_option_mod.hpp |
| adv_turb_field | logical | used |  | tracer_transport.cpp |
| bdy_tke | enumeration | used |  | tracer_transport.cpp, atm_physics.cpp +1 |
| bl_levels | integer | used |  | atm_physics.cpp, hoc_init.hpp +2 |
| bl_mix_w | logical | used |  | bl_imp_du.cpp, bl_option_mod.hpp |
| bl_res_inv | enumeration | used |  | bl_option_mod.hpp |
| bl_scheme | enumeration | used |  | checkpoint.cpp, tracer_transport.cpp +5 |
| blending_hoc | enumeration | used |  | hoc_init.hpp, turb_diff_mod.hpp |
| blending_kprof | enumeration | used |  | turb_diff_mod.hpp, bl_option_mod.hpp |
| c_gust | real | used |  | bl_extra_diags.cpp |
| cap_blended_ml | logical | used |  | bl_option_mod.hpp |
| cbl_mix_fac | real | not used by the Fortran |  |  |
| cbl_opt | enumeration | used |  | bl_option_mod.hpp |
| dec_thres_cloud | real | used |  | bl_option_mod.hpp |
| dec_thres_cu | real | used |  | bl_option_mod.hpp |
| dyn_diag | enumeration | used |  | bl_option_mod.hpp |
| dzrad_disc_opt | enumeration | used |  | bl_option_mod.hpp |
| entr_smooth_dec | enumeration | used |  | bl_option_mod.hpp |
| flux_bc_opt | enumeration | used |  | atm_physics.cpp, bl_option_mod.hpp |
| free_atm_mix | enumeration | used |  | bl_option_mod.hpp |
| fric_heating | logical | used |  | atm_physics.cpp, bl_imp_du.cpp +2 |
| improved_tke_diag | logical | used |  | bl_option_mod.hpp |
| interp_local | enumeration | used |  | bl_option_mod.hpp |
| kprof_cu | enumeration | used |  | bl_option_mod.hpp |
| l_converge_ga | logical | used |  | bl_option_mod.hpp |
| l_use_sml_dsc_fixes | logical | used |  | bl_option_mod.hpp |
| local_above_tkelvs | logical | used |  | hoc_init.hpp |
| my_condense | logical | used |  | hoc_init.hpp |
| my_force_initialise | logical | used |  | hoc_init.hpp |
| my_ini_dbdz_min | real | used |  | hoc_init.hpp |
| my_lowest_pd_surf | enumeration | used |  | hoc_init.hpp |
| my_prod_adj | logical | used |  | hoc_init.hpp |
| my_simeq_solver | enumeration | used |  | hoc_init.hpp |
| near_neut_z_on_l | real | used |  | bl_option_mod.hpp |
| new_kcloudtop | logical | used |  | bl_option_mod.hpp |
| ng_stress | enumeration | used |  | bl_option_mod.hpp |
| noice_in_turb | logical | used |  | atm_physics.cpp, bl_option_mod.hpp |
| num_sweeps_bflux | integer | used |  | bl_option_mod.hpp |
| p_unstable | real | used |  | bl_option_mod.hpp |
| reduce_fa_mix | enumeration | used |  | bl_option_mod.hpp |
| sbl_opt | enumeration | used |  | bl_option_mod.hpp |
| sc_diag_opt | enumeration | used |  | bl_option_mod.hpp |
| sg_orog_mixing | enumeration | used |  | bl_option_mod.hpp |
| shallow_cu_maxtop | real | used |  | bl_option_mod.hpp |
| shcu_buoy | logical | used |  | atm_physics.cpp, hoc_init.hpp |
| shcu_levels | integer | refused | only with `shcu_buoy`, refused where it is reached (mym_ctl) |  |
| tke_levels | integer | used |  | hoc_init.hpp |
| use_l_sq | logical | used |  | hoc_init.hpp |
| zhloc_depth_fac | real | used |  | bl_option_mod.hpp |

### &boundaries

| option | type | port | note | read in |
|---|---|---|---|---|
| blend_frequency | enumeration | used |  | gungho_model.cpp |
| blending_weights | real | used |  | gungho_model.cpp |
| blending_weights_w2v | real | used |  | gungho_model.cpp |
| boundary_e | integer | used |  | gungho_model.cpp |
| boundary_n | integer | used |  | gungho_model.cpp |
| boundary_s | integer | used |  | gungho_model.cpp |
| boundary_w | integer | used |  | gungho_model.cpp |
| edge_cells_ew | integer | used |  | gungho_model.cpp |
| edge_cells_ns | integer | used |  | gungho_model.cpp |
| inner_width_ew | integer | used |  | gungho_model.cpp |
| inner_width_ns | integer | used |  | gungho_model.cpp |
| lbc_bal_meth | enumeration | used |  | gungho_model.cpp |
| lbc_eos_height | integer | used |  | gungho_model.cpp |
| lbc_method | enumeration | used |  | gungho_model.cpp |
| lbc_sort_theta | logical | used |  | gungho_model.cpp |
| limited_area | logical | used |  | gungho_model.cpp |
| normal_only | logical | used |  | gungho_model.cpp |
| outer_width_ew | integer | used |  | gungho_model.cpp |
| outer_width_ns | integer | used |  | gungho_model.cpp |
| output_lbcs | logical | no effect | output only |  |
| rim_width_ew | integer | used |  | gungho_model.cpp |
| rim_width_ns | integer | used |  | gungho_model.cpp |
| solver_boundary_depth | integer | used |  | gungho_model.cpp |
| transport_boundary_depth | integer | used |  | gungho_model.cpp |
| transport_overwrite_freq | enumeration | used |  | gungho_model.cpp |

### &checks

| option | type | port | note | read in |
|---|---|---|---|---|
| limit_cfl | logical | used |  | gungho_model.cpp |
| max_cfl | real | refused | only with `limit_cfl`, which the semi-implicit and TR-BDF2 steppers refuse |  |

### &chemistry

| option | type | port | note | read in |
|---|---|---|---|---|
| chem_scheme | enumeration | used |  | ancil_fill.cpp, start_dump.cpp +6 |
| chem_timestep | integer | used |  | atm_physics.cpp, um_ukca_init.cpp |
| fastjx_dir | character | used |  | um_ukca_init.cpp |
| fastjx_mode | integer | used |  | um_ukca_init.cpp |
| fastjx_numwavel | integer | used |  | um_ukca_init.cpp |
| fastjx_prescutoff | real | used |  | um_ukca_init.cpp |
| fjx_scat_file | character | used |  | um_ukca_init.cpp |
| fjx_solar_file | character | used |  | um_ukca_init.cpp |
| fjx_solcyc_months | integer | used |  | um_ukca_init.cpp |
| fjx_solcyc_type | integer | used |  | um_ukca_init.cpp |
| fjx_spec_file | character | used |  | um_ukca_init.cpp |
| flexchem_opt | enumeration | used |  | gungho_model.cpp, atm_physics.cpp |
| i_chem_timestep_halvings | integer | used |  | um_ukca_init.cpp |
| i_ukca_chem_version | integer | used |  | um_ukca_init.cpp |
| l_ukca_asad_full | logical | used |  | um_ukca_init.cpp |
| l_ukca_linox_scaling | logical | used |  | um_ukca_init.cpp |
| l_ukca_quasinewton | logical | used |  | um_ukca_init.cpp |
| l_ukca_ro2_ntp | logical | used |  | tracer_transport.cpp, um_ukca_init.cpp |
| lightnox_scale_fac | real | used |  | um_ukca_init.cpp |
| photol_scheme | enumeration | used |  | atm_physics.cpp, um_ukca_init.cpp |
| top_bdy_opt | enumeration | used |  | um_ukca_init.cpp |
| ukca_chem_full_chunk_size | integer | used |  | um_ukca_init.cpp |

### &cloud

| option | type | port | note | read in |
|---|---|---|---|---|
| bm_ez_opt | enumeration | used |  | cloud_inputs_mod.hpp |
| cff_spread_rate | real | used |  | cloud_inputs_mod.hpp |
| cld_fsd_hill | logical | used |  | atm_physics.cpp, fsd_parameters_mod.hpp +1 |
| cloud_call_b4_conv | logical | used |  | atm_physics.cpp, conv_comorph.cpp |
| cloud_horizontal_ice_fsd | real | used |  | atm_physics.cpp |
| cloud_horizontal_liq_fsd | real | used |  | atm_physics.cpp |
| cloud_pc2_tol | real | used |  | cloud_inputs_mod.hpp |
| cloud_pc2_tol_2 | real | used |  | cloud_inputs_mod.hpp |
| dbsdtbs_turb_0 | real | used |  | cloud_inputs_mod.hpp |
| ent_coef_bm | real | used |  | cloud_inputs_mod.hpp |
| ez_max | real | used |  | cloud_inputs_mod.hpp |
| falliceshear_method | enumeration | used |  | cloud_inputs_mod.hpp |
| filter_optical_depth | logical | no effect | output only |  |
| fsd_conv_const | real | used |  | cloud_config_mod.hpp |
| fsd_min_conv_frac | real | used |  | cloud_config_mod.hpp |
| fsd_nonconv_ice_const | real | used |  | cloud_config_mod.hpp |
| fsd_nonconv_liq_const | real | used |  | cloud_config_mod.hpp |
| ice_width | real | used |  | cloud_inputs_mod.hpp |
| l_bm_sigma_s_grad | logical | used |  | cloud_inputs_mod.hpp |
| l_bm_tweaks | logical | used |  | cloud_inputs_mod.hpp |
| l_ensure_max_in_cloud_pc2 | logical | used |  | conv_comorph.cpp, pc2_checks_options_mod.hpp |
| max_sigmas | real | used |  | cloud_inputs_mod.hpp |
| min_sigx_ft | real | used |  | cloud_inputs_mod.hpp |
| mphys_erosion | logical | refused now | `.true.` with the UM microphysics and not CASIM (the PC2 erosion was left out) | gungho_model.cpp |
| opt_depth_thresh | real | no effect | output only |  |
| pc2_erosion_numerics | enumeration | used |  | cloud_inputs_mod.hpp |
| pc2_homog_g_method | enumeration | used |  | cloud_inputs_mod.hpp |
| pc2_init_logic | enumeration | used |  | cloud_inputs_mod.hpp |
| pc2_init_method | enumeration | used |  | atm_physics.cpp, cloud_inputs_mod.hpp |
| pc2_turb_horiz | logical | used |  | atm_physics.cpp |
| rh_crit | real | used |  | cloud_config_mod.hpp, cloud_inputs_mod.hpp |
| rh_crit_opt | enumeration | used |  | cloud_inputs_mod.hpp |
| scheme | enumeration | used |  | gungho_model.cpp, tracer_transport.cpp +7 |
| subgrid_qv | logical | used |  | cloud_inputs_mod.hpp |
| turb_var_fac_bm | real | used |  | cloud_inputs_mod.hpp |
| two_d_fsd_factor | real | used |  | rad_input_mod.hpp |
| use_fsd_eff_res | logical | used |  | fsd_parameters_mod.hpp, cloud_config_mod.hpp |

### &comorph

| option | type | port | note | read in |
|---|---|---|---|---|
| ass_min_radius | real | used |  | conv_comorph.cpp |
| autoc_opt | enumeration | used |  | conv_comorph.cpp |
| cf_area_coef | real | used |  | conv_comorph.cpp |
| cf_conv_fac | real | used |  | conv_comorph.cpp |
| coef_auto | real | used |  | conv_comorph.cpp |
| col_eff_coef | real | used |  | conv_comorph.cpp |
| core_ent_cmr | logical | used |  | conv_comorph.cpp |
| core_ent_fac | real | used |  | conv_comorph.cpp |
| drag_coef_cond | real | used |  | conv_comorph.cpp |
| drag_coef_par | real | used |  | conv_comorph.cpp |
| dx_ref | real | used |  | conv_comorph.cpp |
| ent_coef | real | used |  | conv_comorph.cpp |
| hetnuc_temp | real | used |  | conv_comorph.cpp |
| max_cmr | real | used |  | conv_comorph.cpp |
| min_cmr | real | used |  | conv_comorph.cpp |
| min_radius_fac | real | used |  | conv_comorph.cpp |
| n_dndraft_types | integer | used |  | conv_comorph.cpp |
| nconc_cf | real | used |  | conv_comorph.cpp |
| nconc_cl | real | used |  | conv_comorph.cpp |
| nconc_graup | real | used |  | conv_comorph.cpp |
| nconc_rain | real | used |  | conv_comorph.cpp |
| nconc_snow | real | used |  | conv_comorph.cpp |
| overlap_power | real | used |  | conv_comorph.cpp |
| par_gen_core_fac | real | used |  | conv_comorph.cpp |
| par_gen_mass_fac | real | used |  | conv_comorph.cpp |
| par_gen_pert_fac | real | used |  | conv_comorph.cpp |
| par_gen_rhpert | real | used |  | conv_comorph.cpp |
| par_radius_evol_method | enumeration | used |  | conv_comorph.cpp |
| par_radius_init_method | enumeration | used |  | conv_comorph.cpp |
| par_radius_knob | real | used |  | conv_comorph.cpp |
| par_radius_knob_max | real | used |  | conv_comorph.cpp |
| par_radius_ppn_max | real | used |  | conv_comorph.cpp |
| rain_area_min | real | used |  | conv_comorph.cpp |
| resdep_precipramp | logical | used |  | conv_comorph.cpp |
| rho_rim | real | used |  | conv_comorph.cpp |
| tdep_n_cf | real | used |  | conv_comorph.cpp |
| tdep_n_cl | real | used |  | conv_comorph.cpp |
| turb_len_fac | real | used |  | conv_comorph.cpp |
| vent_factor | real | used |  | conv_comorph.cpp |
| wind_w_buoy_fac | real | used |  | conv_comorph.cpp |
| wind_w_fac | real | used |  | conv_comorph.cpp |

### &convection

| option | type | port | note | read in |
|---|---|---|---|---|
| c_mass_sh | real | used |  | cv_run_mod.hpp |
| cape_timescale | real | used |  | cv_run_mod.hpp |
| cca_md_scaling | real | used |  | cv_run_mod.hpp |
| cpress_term | real | used |  | cv_run_mod.hpp |
| cv_scheme | enumeration | used |  | gungho_model.cpp, checkpoint.cpp +5 |
| efrac | real | used |  | cv_run_mod.hpp |
| ent_fac_sh | real | used |  | cv_run_mod.hpp |
| l_conv_prog_dq | logical | used |  | checkpoint.cpp, tracer_transport.cpp +3 |
| l_conv_prog_dtheta | logical | used |  | checkpoint.cpp, tracer_transport.cpp +3 |
| l_cvdiag_ctop_qmax | logical | used |  | cv_run_mod.hpp |
| llcs_first_outer | logical | refused now | `.true.` with a `cv_scheme` other than `lambert_lewis` (the chosen scheme ran in the first outer iteration too) | gungho_model.cpp, cv_run_mod.hpp |
| mparwtr | real | used |  | cv_run_mod.hpp |
| number_of_convection_substeps | integer | used |  | cv_run_mod.hpp |
| orig_mdet_fac | real | used |  | cv_run_mod.hpp |
| prog_ent_grad | real | used |  | cv_run_mod.hpp |
| prog_ent_int | real | used |  | cv_run_mod.hpp |
| prog_ent_max | real | used |  | cv_run_mod.hpp |
| prog_ent_min | real | used |  | cv_run_mod.hpp |
| qlmin | real | used |  | cv_run_mod.hpp |
| r_det | real | used |  | cv_run_mod.hpp |
| thpixs_mid | real | used |  | cv_run_mod.hpp |

### &cosp

| option | type | port | note | read in |
|---|---|---|---|---|
| l_cosp | logical | used |  | checkpoint.cpp, atm_physics.cpp +1 |
| n_cosp_step | integer | used |  | checkpoint.cpp, atm_physics.cpp +1 |
| n_subcol_gen | integer | used |  | atm_physics.cpp, cosp.cpp +2 |

### &damping_layer

| option | type | port | note | read in |
|---|---|---|---|---|
| dl_base | real | used |  | gungho_model.cpp |
| dl_str | real | used |  | gungho_model.cpp |
| dl_type | enumeration | used |  | gungho_model.cpp |

### &departure_points

| option | type | port | note | read in |
|---|---|---|---|---|
| horizontal_limit | enumeration | used |  | gungho_model.cpp |
| horizontal_method | enumeration | refused now | any but `ffsl` with a split scheme (ran as `ffsl`) | gungho_model.cpp |
| n_dep_pt_iterations | integer | refused | only with departure methods other than `ffsl` / `timeaverage`, refused now; the results are not used with those |  |
| share_stencil_extent | logical | used |  | gungho_model.cpp |
| vertical_limit | enumeration | refused | only with departure methods other than `ffsl` / `timeaverage`, refused now; the results are not used with those |  |
| vertical_method | enumeration | refused now | any but `timeaverage` with a split scheme (refused before for `max_vert_cfl_calc` `dep_point` and the semi-Lagrangian weights only) | gungho_model.cpp |
| vertical_sorting | logical | refused | only with departure methods other than `ffsl` / `timeaverage`, refused now; the results are not used with those |  |

### &energy_correction

| option | type | port | note | read in |
|---|---|---|---|---|
| encorr_usage | enumeration | used |  | gungho_model.cpp, checkpoint.cpp |
| integral_method | enumeration | used |  | gungho_model.cpp |
| reset_hours | integer | used |  | gungho_model.cpp |

### &esm_couple

| option | type | port | note | read in |
|---|---|---|---|---|
| l_esm_couple_test | logical | no effect | coupling test output, without the coupler |  |

### &external_forcing

| option | type | port | note | read in |
|---|---|---|---|---|
| diffusion_coefficient | real | refused | only with `wind_forcing` `diffusion` / `filtering`, refused |  |
| diffusion_order | integer | refused | only with `wind_forcing` `diffusion` / `filtering`, refused |  |
| filtering_order | integer | refused | only with `wind_forcing` `diffusion` / `filtering`, refused |  |
| geostrophic_forcing | logical | used |  | gungho_model.cpp |
| hs_random | logical | used |  | gungho_model.cpp |
| pc2_force_response | logical | used |  | gungho_model.cpp, atm_physics.cpp |
| theta_forcing | enumeration | used |  | gungho_model.cpp, ancil.cpp |
| theta_relaxation | logical | used |  | gungho_model.cpp |
| vapour_forcing | enumeration | used |  | gungho_model.cpp |
| vapour_relaxation | logical | used |  | gungho_model.cpp |
| vertadvect_forcing | logical | used |  | gungho_model.cpp |
| wind_forcing | enumeration | used | refuses diffusion, filtering | gungho_model.cpp, ancil.cpp |
| wind_relaxation | logical | used |  | gungho_model.cpp |

### &extrusion

| option | type | port | note | read in |
|---|---|---|---|---|
| domain_height | real | used |  | stochastic_physics.cpp, atm_physics.cpp +5 |
| eta_values | real | used |  | level_heights_mod.hpp, config.cpp |
| method | enumeration | used | refuses geometric, quadratic, and any other name | gungho_model.cpp, level_heights_mod.hpp +1 |
| number_of_layers | integer | used |  | um_ukca_init.cpp, casim_init.cpp +4 |
| planet_radius | real | used |  | gungho_model.cpp, stochastic_physics.cpp +5 |
| stretching_height | real | used |  | gungho_model.cpp |
| stretching_method | enumeration | used |  | gungho_model.cpp |

### &files

| option | type | port | note | read in |
|---|---|---|---|---|
| aerosols_ancil_path | character | used |  | gungho_model.cpp, ancil.cpp |
| albedo_nir_ancil_path | character | used |  | gungho_model.cpp, ancil.cpp |
| albedo_vis_ancil_path | character | used |  | gungho_model.cpp, ancil.cpp |
| ancil_directory | character | used |  | gungho_model.cpp |
| checkpoint_stem_name | character | used |  | config.cpp |
| cloud_drop_no_conc_ancil_path | character | used |  | gungho_model.cpp, ancil.cpp |
| coarse_ancil_directory | character | used | the coarse ozone and aerosol ancillaries (`read_aerosol_mesh`, since the aerosol mesh was ported, 2026-12-22); the urban ones refused (l_urban2t) | gungho_model.cpp |
| diag_stem_name | character | no effect | output only |  |
| dms_conc_ocean_ancil_path | character | used |  | gungho_model.cpp, ancil.cpp |
| ea_ancil_directory | character | used |  | gungho_model.cpp |
| easy_absorption_lw_ancil_path | character | used |  | gungho_model.cpp |
| easy_absorption_sw_ancil_path | character | used |  | gungho_model.cpp |
| easy_asymmetry_lw_ancil_path | character | used |  | gungho_model.cpp |
| easy_asymmetry_sw_ancil_path | character | used |  | gungho_model.cpp |
| easy_extinction_lw_ancil_path | character | used |  | gungho_model.cpp |
| easy_extinction_sw_ancil_path | character | used |  | gungho_model.cpp |
| emiss_bc_biofuel_ancil_path | character | used |  | gungho_model.cpp, ancil.cpp |
| emiss_bc_biomass_ancil_path | character | used |  | gungho_model.cpp, ancil.cpp |
| emiss_bc_biomass_hi_ancil_path | character | used |  | gungho_model.cpp, ancil.cpp |
| emiss_bc_biomass_lo_ancil_path | character | used |  | gungho_model.cpp, ancil.cpp |
| emiss_bc_fossil_ancil_path | character | used |  | gungho_model.cpp, ancil.cpp |
| emiss_c2h6_ancil_path | character | used |  | gungho_model.cpp |
| emiss_c3h8_ancil_path | character | used |  | gungho_model.cpp |
| emiss_c5h8_ancil_path | character | used |  | gungho_model.cpp |
| emiss_ch4_ancil_path | character | used |  | gungho_model.cpp |
| emiss_co_ancil_path | character | used |  | gungho_model.cpp |
| emiss_dms_land_ancil_path | character | used |  | gungho_model.cpp, ancil.cpp |
| emiss_hcho_ancil_path | character | used |  | gungho_model.cpp |
| emiss_me2co_ancil_path | character | used |  | gungho_model.cpp |
| emiss_mecho_ancil_path | character | used |  | gungho_model.cpp |
| emiss_meoh_ancil_path | character | used |  | gungho_model.cpp |
| emiss_monoterp_ancil_path | character | used |  | gungho_model.cpp, ancil.cpp |
| emiss_murk_ancil_path | character | used |  | gungho_model.cpp, ancil.cpp |
| emiss_nh3_ancil_path | character | used |  | gungho_model.cpp |
| emiss_no_aircrft_ancil_path | character | used |  | gungho_model.cpp |
| emiss_no_ancil_path | character | used |  | gungho_model.cpp |
| emiss_om_biofuel_ancil_path | character | used |  | gungho_model.cpp, ancil.cpp |
| emiss_om_biomass_ancil_path | character | used |  | gungho_model.cpp, ancil.cpp |
| emiss_om_biomass_hi_ancil_path | character | used |  | gungho_model.cpp, ancil.cpp |
| emiss_om_biomass_lo_ancil_path | character | used |  | gungho_model.cpp, ancil.cpp |
| emiss_om_fossil_ancil_path | character | used |  | gungho_model.cpp, ancil.cpp |
| emiss_so2_high_ancil_path | character | used |  | gungho_model.cpp, ancil.cpp |
| emiss_so2_low_ancil_path | character | used |  | gungho_model.cpp, ancil.cpp |
| emiss_so2_nat_ancil_path | character | used |  | gungho_model.cpp, ancil.cpp |
| gas_mmr_ancil_path | character | refused now, set by a suite task | the file of `ancil_option` `idealised` |  |
| h2o2_limit_ancil_path | character | used |  | gungho_model.cpp |
| ho2_ancil_path | character | used |  | gungho_model.cpp |
| hydtop_ancil_path | character | used |  | gungho_model.cpp, ancil.cpp |
| iau_addinf_path | character | used |  | gungho_model.cpp |
| iau_bcorr_path | character | used |  | gungho_model.cpp |
| iau_path | character | used |  | gungho_model.cpp |
| iau_pert_path | character | used |  | gungho_model.cpp |
| iau_sst_path | character | used |  | gungho_model.cpp |
| iau_surf_path | character | used |  | gungho_model.cpp |
| internal_flux_ancil_path | character | refused | goes with `non_uniform`, refused now |  |
| land_area_ancil_path | character | used |  | gungho_model.cpp, ancil.cpp |
| lbc_directory | character | used |  | gungho_model.cpp, ancil.cpp |
| lbc_filename | character | used |  | gungho_model.cpp, ancil.cpp |
| ls_directory | character | no effect | the linearisation state; the nonlinear model only reads it into a file list |  |
| ls_filename | character | no effect | the linearisation state; the nonlinear model only reads it into a file list |  |
| no3_ancil_path | character | used |  | gungho_model.cpp |
| nudging_directory | character | used |  | gungho_model.cpp, ancil.cpp |
| nudging_filename | character | used |  | gungho_model.cpp, ancil.cpp |
| o3_ancil_path | character | used |  | gungho_model.cpp |
| oh_ancil_path | character | used |  | gungho_model.cpp |
| orography_mean_ancil_path | character | used |  | gungho_model.cpp, ancil.cpp |
| orography_subgrid_ancil_path | character | used |  | gungho_model.cpp, ancil.cpp |
| ozone_ancil_path | character | used |  | gungho_model.cpp, ancil.cpp |
| plant_func_ancil_path | character | used |  | gungho_model.cpp, ancil.cpp |
| sea_ancil_path | character | used |  | gungho_model.cpp, ancil.cpp |
| sea_ice_ancil_path | character | used |  | gungho_model.cpp, ancil.cpp |
| snow_analysis_ancil_path | character | refused | only with `snow_source` `surf`, refused with a start dump |  |
| soil_ancil_path | character | used |  | gungho_model.cpp, ancil.cpp |
| soil_dust_ancil_path | character | used |  | gungho_model.cpp, ancil.cpp |
| soil_rough_ancil_path | character | used |  | gungho_model.cpp, ancil.cpp |
| sst_ancil_path | character | used |  | gungho_model.cpp, ancil.cpp |
| start_dump_directory | character | used |  | gungho_model.cpp |
| start_dump_filename | character | used |  | gungho_model.cpp |
| surface_frac_ancil_path | character | used |  | gungho_model.cpp, ancil.cpp |
| urban_ancil_path | character | refused | a coarse or urban ancillary, refused (coarse_*_ancil, l_urban2t) |  |

### &finite_element

| option | type | port | note | read in |
|---|---|---|---|---|
| cellshape | enumeration | no effect | only quadrilaterals can be run |  |
| coord_order | integer | used |  | config.cpp |
| coord_order_nonprime | integer | used |  | config.cpp |
| coord_space | enumeration | used |  | config.cpp |
| coord_system | enumeration | used |  | config.cpp |
| element_order_h | integer | used |  | config.cpp |
| element_order_v | integer | used |  | config.cpp |
| nqp_h_exact | integer | derived | worked out from other options |  |
| nqp_v_exact | integer | derived | worked out from other options |  |
| rehabilitate | logical | used |  | gravity_wave.cpp |
| vorticity_in_w1 | logical | used |  | gungho_model.cpp |

### &formulation

| option | type | port | note | read in |
|---|---|---|---|---|
| dlayer_on | logical | used |  | gungho_model.cpp |
| dry_static_adjust | logical | used |  | gungho_model.cpp |
| eos_method | enumeration | used |  | gungho_model.cpp |
| exner_from_eos | logical | used |  | gungho_model.cpp |
| horizontal_physics_predictor | logical | used |  | gungho_model.cpp |
| horizontal_transport_predictor | logical | used |  | gungho_model.cpp |
| init_exner_bt | logical | used |  | gungho_model.cpp |
| l_multigrid | logical | used |  | gravity_wave.cpp, gungho_model.cpp |
| lagged_orog | logical | used |  | gungho_model.cpp |
| moisture_formulation | enumeration | used | refuses active, passive | gungho_model.cpp |
| moisture_in_solver | logical | used |  | gungho_model.cpp |
| p2theta_vert | logical | used |  | gungho_model.cpp |
| rotating | logical | used |  | gravity_wave.cpp, gungho_model.cpp |
| shallow | logical | used |  | gungho_model.cpp |
| si_momentum_equation | logical | used |  | gungho_model.cpp |
| solver_moisture_conservation | logical | used |  | gungho_model.cpp |
| theta_moist_source | logical | used |  | gungho_model.cpp |
| use_multires_coupling | logical | used |  | gungho_model.cpp |
| use_physics | logical | used |  | gungho_model.cpp |
| use_wavedynamics | logical | used |  | gungho_model.cpp |
| vector_invariant | logical | used |  | gungho_model.cpp |

### &geostrophic_forcing

| option | type | port | note | read in |
|---|---|---|---|---|
| coordinate | enumeration | used | refuses pressure | gungho_model.cpp |
| heights | real | used |  | gungho_model.cpp |
| number_heights | integer | used |  | gungho_model.cpp |
| number_times | integer | used |  | gungho_model.cpp |
| profile_data_u | real | used |  | gungho_model.cpp |
| profile_data_v | real | used |  | gungho_model.cpp |
| times | real | used |  | gungho_model.cpp |

### &helmholtz_solver

| option | type | port | note | read in |
|---|---|---|---|---|
| fail_on_non_converged | logical | used |  | gravity_wave.cpp, gungho_model.cpp |
| gcrk | integer | used |  | gravity_wave.cpp, gungho_model.cpp |
| jacobi_relaxation | real | refused | only with the `jacobi` solver, refused |  |
| method | enumeration | used | refuses cg, fgmres, gmres, jacobi | gravity_wave.cpp, gungho_model.cpp |
| monitor_convergence | logical | used |  | gravity_wave.cpp, gungho_model.cpp |
| normalise | logical | used |  | gungho_model.cpp |
| preconditioner | enumeration | used |  | gravity_wave.cpp, gungho_model.cpp |
| si_pressure_a_tol | real | used |  | gungho_model.cpp |
| si_pressure_maximum_iterations | integer | used |  | gravity_wave.cpp, gungho_model.cpp |
| si_pressure_tolerance | real | used |  | gravity_wave.cpp, gungho_model.cpp |

### &iau

| option | type | port | note | read in |
|---|---|---|---|---|
| iau_ainc_multifile | logical | used |  | gungho_model.cpp |
| iau_mode | enumeration | used |  | gungho_model.cpp |
| iau_outerloop | logical | used |  | gungho_model.cpp |
| iau_pc2 | logical | used |  | gungho_model.cpp |
| iau_tendency_addinf | logical | used |  | gungho_model.cpp |
| iau_tendency_ainc | logical | used |  | gungho_model.cpp |
| iau_tendency_bcorr | logical | used |  | gungho_model.cpp |
| iau_tendency_pertinc | logical | used |  | gungho_model.cpp |
| iau_ts_start | integer | used |  | gungho_model.cpp |
| iau_use_addinf | logical | used |  | gungho_model.cpp |
| iau_use_bcorr | logical | used |  | gungho_model.cpp |
| iau_use_level_one_temp | logical | used |  | gungho_model.cpp |
| iau_use_pertinc | logical | used |  | gungho_model.cpp |
| iau_wet_density | logical | used |  | gungho_model.cpp |
| iau_window_length | integer | used |  | gungho_model.cpp |

### &iau_addinf_io

| option | type | port | note | read in |
|---|---|---|---|---|
| filename | character | used |  | gungho_model.cpp |
| name | character | used |  | gungho_model.cpp |
| start_time | integer | used |  | gungho_model.cpp |

### &iau_ainc_io

| option | type | port | note | read in |
|---|---|---|---|---|
| filename | character | used |  | gungho_model.cpp |
| name | character | used |  | gungho_model.cpp |
| start_time | integer | used |  | gungho_model.cpp |

### &iau_bcorr_io

| option | type | port | note | read in |
|---|---|---|---|---|
| filename | character | used |  | gungho_model.cpp |
| name | character | used |  | gungho_model.cpp |
| start_time | integer | used |  | gungho_model.cpp |

### &ideal_surface

| option | type | port | note | read in |
|---|---|---|---|---|
| canopy_height | real | used |  | ideal_surface_config_mod.hpp |
| leaf_area_index | real | used |  | ideal_surface_config_mod.hpp |
| n_snow_layers | integer | used |  | ideal_surface_config_mod.hpp |
| snow_depth | real | used |  | ideal_surface_config_mod.hpp |
| snow_layer_ice_mass | real | used |  | ideal_surface_config_mod.hpp |
| snow_layer_temp | real | used |  | ideal_surface_config_mod.hpp |
| snow_layer_thickness | real | used |  | ideal_surface_config_mod.hpp |
| soil_moisture | real | used |  | atm_physics.cpp, ideal_surface_config_mod.hpp |
| soil_temperature | real | used |  | atm_physics.cpp, ideal_surface_config_mod.hpp |
| surf_tile_fracs | real | used |  | atm_physics.cpp, ideal_surface_config_mod.hpp |
| surf_tile_temps | real | used |  | ideal_surface_config_mod.hpp |
| tile_snow_mass | real | used |  | ideal_surface_config_mod.hpp |

### &idealised

| option | type | port | note | read in |
|---|---|---|---|---|
| f_lon | real | derived | worked out from other options |  |
| f_lon_deg | real | used |  | gungho_model.cpp |
| perturb_init | logical | used |  | gungho_model.cpp |
| perturb_magnitude | integer | used |  | gungho_model.cpp |
| perturb_seed | integer | used |  | gungho_model.cpp |
| test | enumeration | used | refuses the tests the port does not name | gungho_model.cpp |

### &initial_density

| option | type | port | note | read in |
|---|---|---|---|---|
| density_background | real | refused | only with idealised tests that are refused |  |
| density_max | real | refused | only with idealised tests that are refused |  |
| r1 | real | refused | only with idealised tests that are refused |  |
| r2 | real | refused | only with idealised tests that are refused |  |
| x1 | real | refused | only with idealised tests that are refused |  |
| x2 | real | refused | only with idealised tests that are refused |  |
| y1 | real | refused | only with idealised tests that are refused |  |
| y2 | real | refused | only with idealised tests that are refused |  |
| z1 | real | not used by the Fortran |  |  |
| z2 | real | not used by the Fortran |  |  |

### &initial_pressure

| option | type | port | note | read in |
|---|---|---|---|---|
| method | enumeration | used |  | gravity_wave.cpp, gungho_model.cpp |
| surface_pressure | real | used |  | gravity_wave.cpp, gungho_model.cpp |

### &initial_temperature

| option | type | port | note | read in |
|---|---|---|---|---|
| bvf_square | real | used |  | gravity_wave.cpp, gungho_model.cpp |
| pert_centre | real | used |  | gravity_wave.cpp, gungho_model.cpp |
| pert_width_scaling | real | used |  | gravity_wave.cpp, gungho_model.cpp |
| perturb | enumeration | used |  | gungho_model.cpp |
| profile_data | real | used |  | gungho_model.cpp, profile_interp.cpp |
| profile_heights | real | used |  | gungho_model.cpp, profile_interp.cpp |
| profile_size | integer | used |  | gungho_model.cpp, profile_interp.cpp |
| profile_variable | enumeration | used |  | gungho_model.cpp |
| theta_pert_end | real | used |  | gungho_model.cpp |
| theta_pert_size | real | used |  | gungho_model.cpp |
| theta_pert_start | real | used |  | gungho_model.cpp |
| theta_surf | real | used |  | gungho_model.cpp |

### &initial_vapour

| option | type | port | note | read in |
|---|---|---|---|---|
| profile_data | real | used |  | gungho_model.cpp, profile_interp.cpp |
| profile_heights | real | used |  | gungho_model.cpp, profile_interp.cpp |
| profile_size | integer | used |  | gungho_model.cpp, profile_interp.cpp |
| profile_variable | enumeration | used |  | gungho_model.cpp |

### &initial_wind

| option | type | port | note | read in |
|---|---|---|---|---|
| nl_constant | real | refused | only with wind profiles that are refused |  |
| profile | enumeration | used | refuses the profiles the port does not name | gravity_wave.cpp, gungho_model.cpp |
| profile_data_u | real | used |  | gungho_model.cpp, profile_interp.cpp |
| profile_data_v | real | used |  | gungho_model.cpp, profile_interp.cpp |
| profile_data_w | real | used |  | gungho_model.cpp, profile_interp.cpp |
| profile_heights_uv | real | used |  | gungho_model.cpp, profile_interp.cpp |
| profile_heights_w | real | used |  | gungho_model.cpp, profile_interp.cpp |
| profile_size_uv | integer | used |  | gungho_model.cpp, profile_interp.cpp |
| profile_size_w | integer | used |  | gungho_model.cpp, profile_interp.cpp |
| sbr_angle_lat | real | used |  | gungho_model.cpp |
| sbr_angle_lon | real | used |  | gungho_model.cpp |
| shear | real | refused | only with wind profiles that are refused |  |
| smp_init_wind | logical | used |  | gungho_model.cpp |
| u0 | real | used |  | gravity_wave.cpp, gungho_model.cpp |
| v0 | real | used |  | gungho_model.cpp |
| wavelength | real | used |  | gungho_model.cpp |
| wind_time_period | real | refused | only with wind profiles that are refused |  |

### &initialization

| option | type | port | note | read in |
|---|---|---|---|---|
| ancil_option | enumeration | refused now, set by a suite task | any but `none` with `init_option` `analytic` (`idealised` is set by 1 task); `start_dump` with a start dump was refused before (1 task) | gungho_model.cpp, atm_physics.cpp |
| coarse_aerosol_ancil | logical | used |  | ancil_fill.cpp, ancil.cpp |
| coarse_orography_ancil | logical | used |  | ancil_fill.cpp, ancil.cpp |
| coarse_ozone_ancil | logical | used |  | ancil_fill.cpp, ancil.cpp |
| init_eos_height | integer | used |  | gungho_model.cpp |
| init_exner_method | enumeration | used | refuses dump | gungho_model.cpp |
| init_option | enumeration | refused now, set by a suite task | `checkpoint_dump` (3 tasks; ran as `analytic`), `fe_start_dump` (the Fortran stops too) | gungho_model.cpp, atm_physics.cpp +1 |
| init_sort_theta | logical | used |  | gungho_model.cpp |
| lbc_option | enumeration | used |  | gungho_model.cpp, checkpoint.cpp +1 |
| ls_option | enumeration | no effect | the linearisation state; the nonlinear model only reads it into a file list |  |
| read_w2h_wind | logical | used |  | gungho_model.cpp |
| regrav_interp | logical | used |  | gungho_model.cpp |
| sea_ice_source | enumeration | used |  | ancil_fill.cpp, ancil.cpp |
| snow_source | enumeration | used |  | ancil_fill.cpp, ancil.cpp |
| sst_source | enumeration | used |  | ancil_fill.cpp, ancil.cpp |
| zero_w2v_wind | logical | used |  | gungho_model.cpp |

### &io

| option | type | port | note | read in |
|---|---|---|---|---|
| checkpoint_read | logical | used |  | hoc_init.hpp, config.cpp |
| checkpoint_times | real | used |  | config.cpp |
| checkpoint_write | logical | used |  | config.cpp |
| counter_output_suffix | character | no effect | timers, counters and log |  |
| diag_active_files | character | used |  | config.cpp |
| diag_always_on_sampling | logical | used |  | atm_physics.cpp, config.cpp |
| diagnostic_frequency | integer | used |  | config.cpp |
| end_of_run_checkpoint | logical | used |  | config.cpp |
| file_convention | enumeration | no effect | output only | config.cpp |
| multifile_io | logical | used |  | gungho_model.cpp |
| nodal_output_on_w3 | logical | no effect | output only |  |
| subroutine_counters | logical | no effect | timers, counters and log |  |
| subroutine_timers | logical | no effect | timers, counters and log |  |
| timer_output_path | character | no effect | timers, counters and log |  |
| use_xios_io | logical | used |  | atm_physics.cpp, config.cpp |
| write_conservation_diag | logical | used |  | gungho_model.cpp |
| write_diag | logical | used |  | atm_physics.cpp, config.cpp |
| write_dump | logical | no effect | the Fortran stops with `.true.` (not supported) |  |
| write_fluxes | logical | no effect | output only |  |
| write_initial | logical | used |  | config.cpp |
| write_minmax_tseries | logical | no effect | output only |  |

### &jules_hydrology

| option | type | port | note | read in |
|---|---|---|---|---|
| l_hydrology | logical | used |  | jules_hydrology_mod.hpp |
| l_inland | logical | used |  | jules_hydrology_mod.hpp |
| l_var_rainfrac | logical | used |  | mphys.cpp, jules_hydrology_mod.hpp |

### &jules_model_environment_lfric

| option | type | port | note | read in |
|---|---|---|---|---|
| l_jules_parent | enumeration | no effect | one value only |  |

### &jules_nvegparm

| option | type | port | note | read in |
|---|---|---|---|---|
| albsnc_nvg_io | real | used |  | jules_albedo_mod.hpp |
| albsnf_nvg_io | real | used |  | jules_albedo_mod.hpp |
| albsnf_nvgl_io | real | used |  | jules_albedo_mod.hpp |
| albsnf_nvgu_io | real | used |  | jules_albedo_mod.hpp |
| catch_nvg_io | real | used |  | nvegparm_mod.hpp |
| ch_nvg_io | real | used |  | nvegparm_mod.hpp |
| emis_nvg_io | real | used |  | nvegparm_mod.hpp |
| gs_nvg_io | real | used |  | nvegparm_mod.hpp |
| infil_nvg_io | real | used |  | nvegparm_mod.hpp |
| vf_nvg_io | real | used |  | nvegparm_mod.hpp |
| z0_nvg_io | real | used |  | nvegparm_mod.hpp |
| z0hm_nvg_io | real | used |  | jules_exp.cpp |

### &jules_pftparm

| option | type | port | note | read in |
|---|---|---|---|---|
| a_wl_io | real | used |  | pftparm_mod.hpp |
| a_ws_io | real | used |  | pftparm_mod.hpp |
| act_jmax_io | real | refused | only with `photo_farquhar`, refused |  |
| act_vcmax_io | real | refused | only with `photo_farquhar`, refused |  |
| aef_io | real | refused | only with `l_bvoc_emis`, refused |  |
| albsnc_max_io | real | refused | only with `l_spec_albedo` `.false.`, refused |  |
| albsnc_min_io | real | refused | only with `l_spec_albedo` `.false.`, refused |  |
| albsnf_max_io | real | refused | only with `l_spec_albedo` `.false.`, refused |  |
| albsnf_maxl_io | real | refused | only with `l_spec_albedo` `.false.`, refused |  |
| albsnf_maxu_io | real | refused | only with `l_spec_albedo` `.false.`, refused |  |
| alnir_io | real | used |  | pftparm_mod.hpp |
| alnirl_io | real | used |  | jules_albedo_mod.hpp |
| alniru_io | real | used |  | jules_albedo_mod.hpp |
| alpar_io | real | used |  | pftparm_mod.hpp |
| alparl_io | real | used |  | jules_albedo_mod.hpp |
| alparu_io | real | used |  | jules_albedo_mod.hpp |
| alpha_elec_io | real | refused | only with `photo_farquhar`, refused |  |
| alpha_io | real | used |  | pftparm_mod.hpp |
| avg_ba_io | real | no effect | INFERNO only |  |
| b_wl_io | real | used |  | pftparm_mod.hpp |
| c3_io | enumeration | used |  | pftparm_mod.hpp |
| can_struct_a_io | real | used |  | pftparm_mod.hpp |
| catch0_io | real | used |  | pftparm_mod.hpp |
| ccleaf_max_io | real | no effect | INFERNO only |  |
| ccleaf_min_io | real | no effect | INFERNO only |  |
| ccwood_max_io | real | no effect | INFERNO only |  |
| ccwood_min_io | real | no effect | INFERNO only |  |
| ci_st_io | real | refused | only with `l_bvoc_emis`, refused |  |
| dcatch_dlai_io | real | used |  | pftparm_mod.hpp |
| deact_jmax_io | real | refused | only with `photo_farquhar`, refused |  |
| deact_vcmax_io | real | refused | only with `photo_farquhar`, refused |  |
| dfp_dcuo_io | real | refused | only with `l_o3_damage`, refused |  |
| dgl_dm_io | real | used |  | pftparm_mod.hpp |
| dgl_dt_io | real | used |  | pftparm_mod.hpp |
| dqcrit_io | real | used |  | pftparm_mod.hpp |
| ds_jmax_io | real | refused | only with `photo_farquhar`, refused |  |
| ds_vcmax_io | real | refused | only with `photo_farquhar`, refused |  |
| dust_veg_scj_io | real | used |  | pftparm_mod.hpp |
| dz0v_dh_io | real | used |  | pftparm_mod.hpp |
| emis_pft_io | real | used |  | pftparm_mod.hpp |
| eta_sl_io | real | used |  | pftparm_mod.hpp |
| f0_io | real | used |  | pftparm_mod.hpp |
| fd_io | real | used |  | pftparm_mod.hpp |
| fef_bc_io | real | no effect | INFERNO only |  |
| fef_c2h4_io | real | no effect | INFERNO only |  |
| fef_c2h6_io | real | no effect | INFERNO only |  |
| fef_c3h8_io | real | no effect | INFERNO only |  |
| fef_ch4_io | real | no effect | INFERNO only |  |
| fef_co2_io | real | no effect | INFERNO only |  |
| fef_co_io | real | no effect | INFERNO only |  |
| fef_dms_io | real | no effect | INFERNO only |  |
| fef_hcho_io | real | no effect | INFERNO only |  |
| fef_mecho_io | real | no effect | INFERNO only |  |
| fef_nh3_io | real | no effect | INFERNO only |  |
| fef_nox_io | real | no effect | INFERNO only |  |
| fef_oc_io | real | no effect | INFERNO only |  |
| fef_so2_io | real | no effect | INFERNO only |  |
| fire_mort_io | real | no effect | INFERNO only |  |
| fl_o3_ct_io | real | refused | only with `l_o3_damage`, refused |  |
| fsmc_mod_io | enumeration | used |  | pftparm_mod.hpp |
| fsmc_of_io | real | used |  | pftparm_mod.hpp |
| fsmc_p0_io | real | used |  | pftparm_mod.hpp |
| g1_stomata_io | real | used |  | pftparm_mod.hpp |
| g_leaf_0_io | real | used |  | pftparm_mod.hpp |
| glmin_io | real | used |  | pftparm_mod.hpp |
| gpp_st_io | real | refused | only with `l_bvoc_emis`, refused |  |
| gsoil_f_io | real | used |  | pftparm_mod.hpp |
| hw_sw_io | real | used |  | pftparm_mod.hpp |
| ief_io | real | refused | only with `l_bvoc_emis`, refused |  |
| infil_f_io | real | used |  | pftparm_mod.hpp |
| jv25_ratio_io | real | refused | only with `photo_farquhar`, refused |  |
| kext_io | real | used |  | pftparm_mod.hpp |
| kn_io | real | used |  | pftparm_mod.hpp |
| knl_io | real | used |  | pftparm_mod.hpp |
| kpar_io | real | used |  | pftparm_mod.hpp |
| lai_alb_lim_io | real | used |  | jules_albedo_mod.hpp |
| lma_io | real | used |  | pftparm_mod.hpp |
| mef_io | real | refused | only with `l_bvoc_emis`, refused |  |
| neff_io | real | used |  | pftparm_mod.hpp |
| nl0_io | real | used |  | pftparm_mod.hpp |
| nmass_io | real | used |  | pftparm_mod.hpp |
| nr_io | real | used |  | pftparm_mod.hpp |
| nr_nl_io | real | used |  | pftparm_mod.hpp |
| ns_nl_io | real | used |  | pftparm_mod.hpp |
| nsw_io | real | used |  | pftparm_mod.hpp |
| omega_io | real | used |  | pftparm_mod.hpp |
| omegal_io | real | used |  | jules_albedo_mod.hpp |
| omegau_io | real | used |  | jules_albedo_mod.hpp |
| omnir_io | real | used |  | pftparm_mod.hpp |
| omnirl_io | real | used |  | jules_albedo_mod.hpp |
| omniru_io | real | used |  | jules_albedo_mod.hpp |
| orient_io | enumeration | used |  | pftparm_mod.hpp |
| pft_name_io | character | used |  | jules_exp.cpp, pftparm_mod.hpp +1 |
| psi_close_io | real | used |  | pftparm_mod.hpp |
| psi_open_io | real | used |  | pftparm_mod.hpp |
| q10_leaf_io | real | used |  | pftparm_mod.hpp |
| r_grow_io | real | used |  | pftparm_mod.hpp |
| rootd_ft_io | real | used |  | pftparm_mod.hpp |
| sigl_io | real | used |  | pftparm_mod.hpp |
| sox_a_io | real | refused | only with a `stomata_model` that is refused |  |
| sox_p50_io | real | refused | only with a `stomata_model` that is refused |  |
| sox_rp_min_io | real | refused | only with a `stomata_model` that is refused |  |
| sug_g0_io | real | refused | only with `l_sugar`, refused |  |
| sug_grec_io | real | refused | only with `l_sugar`, refused |  |
| sug_yg_io | real | refused | only with `l_sugar`, refused |  |
| tef_io | real | refused | only with `l_bvoc_emis`, refused |  |
| tleaf_of_io | real | used |  | pftparm_mod.hpp |
| tlow_io | real | used |  | pftparm_mod.hpp |
| tupp_io | real | used |  | pftparm_mod.hpp |
| vint_io | real | used |  | pftparm_mod.hpp |
| vsl_io | real | used |  | pftparm_mod.hpp |
| z0hm_pft_io | real | used |  | jules_exp.cpp |
| z0v_io | real | used |  | pftparm_mod.hpp |

### &jules_radiation

| option | type | port | note | read in |
|---|---|---|---|---|
| fixed_sea_albedo | real | used |  | jules_radiation_mod.hpp |
| i_sea_alb_method | enumeration | used |  | jules_radiation_mod.hpp |
| l_albedo_obs | logical | used |  | ancil_fill.cpp, checkpoint.cpp +3 |
| l_hapke_soil | logical | used |  | jules_radiation_mod.hpp |
| l_niso_direct | logical | used |  | jules_radiation_mod.hpp |
| l_partition_albsoil | logical | used |  | jules_radiation_mod.hpp |
| l_sea_alb_var_chl | logical | used |  | ancil_fill.cpp, checkpoint.cpp +2 |
| l_spec_alb_bs | logical | used |  | jules_radiation_mod.hpp |
| l_spec_albedo | logical | used |  | atm_physics.cpp, jules_radiation_mod.hpp |
| ratio_albsoil | real | used |  | jules_radiation_mod.hpp |
| swdn_frac_albsoil | real | used |  | jules_radiation_mod.hpp |

### &jules_sea_seaice

| option | type | port | note | read in |
|---|---|---|---|---|
| alpham | real | used |  | jules_ssi_albedo_jls_mod.cpp |
| amip_ice_thick | logical | used |  | ancil_fill.cpp |
| beta_evap | real | used |  | jules_sea_seaice_mod.hpp |
| buddy_sea | enumeration | used |  | atm_fields.cpp, jules_sea_seaice_mod.hpp |
| cdn_hw_sea | real | used |  | jules_sea_seaice_mod.hpp |
| cdn_max_sea | real | used |  | jules_sea_seaice_mod.hpp |
| dtice | real | used |  | jules_ssi_albedo_jls_mod.cpp, jules_sea_seaice_mod.hpp |
| emis_sea | real | used |  | jules_sea_seaice_mod.hpp |
| emis_sice | real | used |  | jules_sea_seaice_mod.hpp |
| hcap_sea | real | used |  | jules_sea_seaice_mod.hpp |
| i_high_wind_drag | enumeration | used |  | jules_sea_seaice_mod.hpp |
| iseasurfalg | enumeration | used |  | jules_sea_seaice_mod.hpp |
| kappa_seasurf | real | used |  | c_kappai_mod.hpp |
| kappai | real | used |  | atm_physics.cpp, jules_sea_seaice_mod.hpp |
| kappai_snow | real | no effect | only read with `l_cice_alb`, i.e. coupled sea ice (the port refuses it) | jules_sea_seaice_mod.hpp |
| l_10m_neut | logical | used |  | jules_sea_seaice_mod.hpp |
| l_iceformdrag_lupkes | logical | used |  | jules_sea_seaice_mod.hpp |
| l_sice_heatflux | logical | used |  | jules_sea_seaice_mod.hpp |
| l_stability_lupkes | logical | used |  | jules_sea_seaice_mod.hpp |
| l_use_dtstar_sea | logical | used |  | jules_sea_seaice_mod.hpp |
| l_zenith_albedo | logical | no effect | only read with `l_cice_alb`, i.e. coupled sea ice (the port refuses it) |  |
| meltpond_alb_vn | enumeration | no effect | only read with `l_cice_alb`, i.e. coupled sea ice (the port refuses it) |  |
| nice | integer | used |  | jules_sea_seaice_mod.hpp |
| snow_grain_size_max | real | no effect | only read with `l_cice_alb`, i.e. coupled sea ice (the port refuses it) |  |
| snow_grain_size_min | real | no effect | only read with `l_cice_alb`, i.e. coupled sea ice (the port refuses it) |  |
| snowpatch | real | no effect | only read with `l_cice_alb`, i.e. coupled sea ice (the port refuses it) |  |
| u_cdn_hw | real | used |  | jules_sea_seaice_mod.hpp |
| u_cdn_max | real | used |  | jules_sea_seaice_mod.hpp |
| z0h_specified | real | used |  | jules_sea_seaice_mod.hpp |
| z0m_specified | real | used |  | jules_sea_seaice_mod.hpp |

### &jules_snow

| option | type | port | note | read in |
|---|---|---|---|---|
| can_clump | real | used |  | jules_albedo_mod.hpp |
| cansnowpft | logical | used |  | jules_snow_mod.hpp |
| i_basal_melting_opt | enumeration | used |  | jules_snow_mod.hpp |
| i_grain_growth_opt | enumeration | used |  | jules_snow_mod.hpp |
| i_relayer_opt | enumeration | used |  | jules_snow_mod.hpp |
| n_lai_exposed | real | used |  | jules_albedo_mod.hpp |
| rho_snow_fresh | real | used |  | jules_albedo_mod.hpp |
| unload_rate_u | real | used |  | jules_snow_mod.hpp |

### &jules_soil

| option | type | port | note | read in |
|---|---|---|---|---|
| l_dpsids_dsdz | logical | used |  | jules_soil_mod.hpp |
| l_soil_sat_down | logical | used |  | jules_soil_mod.hpp |
| l_vg_soil | logical | used |  | jules_soil_mod.hpp |

### &jules_surface

| option | type | port | note | read in |
|---|---|---|---|---|
| all_tiles | enumeration | used |  | jules_surface_mod.hpp |
| anthrop_heat_mean | real | refused | only with `anthrop_heat_option` `flanner`, refused |  |
| anthrop_heat_option | enumeration | used | refuses flanner | jules_urban_mod.hpp |
| beta1 | real | used |  | jules_surface_mod.hpp |
| beta2 | real | used |  | jules_surface_mod.hpp |
| beta_cnv_bl | real | used |  | jules_surface_mod.hpp |
| cor_mo_iter | enumeration | used |  | jules_surface_mod.hpp |
| fd_hill_option | enumeration | used |  | jules_surface_mod.hpp |
| fd_stability_dep | enumeration | used |  | jules_surface_mod.hpp |
| formdrag | enumeration | used |  | atm_physics.cpp, hoc_init.hpp +1 |
| fwe_c3 | real | used |  | jules_surface_mod.hpp |
| fwe_c4 | real | used |  | jules_surface_mod.hpp |
| hleaf | real | used |  | jules_surface_mod.hpp |
| hwood | real | used |  | jules_surface_mod.hpp |
| i_modiscopt | enumeration | used |  | jules_surface_mod.hpp |
| iscrntdiag | enumeration | used |  | jules_surface_mod.hpp |
| l_anthrop_heat_src | logical | used |  | jules_urban_mod.hpp |
| l_elev_land_ice | logical | used |  | jules_surface_mod.hpp |
| l_elev_lw_down | logical | used |  | jules_surface_mod.hpp |
| l_epot_corr | logical | used |  | jules_surface_mod.hpp |
| l_flake_model | logical | used |  | jules_surface_mod.hpp |
| l_land_ice_imp | logical | used |  | jules_surface_mod.hpp |
| l_mo_buoyancy_calc | logical | used |  | jules_surface_mod.hpp |
| l_point_data | logical | refused now | `.true.` with JULES (ran as `.false.`) | gungho_model.cpp |
| l_urban2t | logical | used |  | ancil_fill.cpp, checkpoint.cpp +8 |
| l_vary_z0m_soil | logical | used |  | ancil_fill.cpp, checkpoint.cpp +2 |
| orog_drag_param | real | used |  | jules_surface_mod.hpp |
| srf_ex_cnv_gust | logical | used |  | checkpoint.cpp, jules_surface_mod.hpp |

### &jules_surface_types

| option | type | port | note | read in |
|---|---|---|---|---|
| brd_leaf | integer | used |  | jules_exp.cpp, um_ukca_init.cpp +2 |
| c3_grass | integer | used |  | atm_physics.cpp, jules_exp.cpp +3 |
| c4_grass | integer | used |  | jules_exp.cpp, um_ukca_init.cpp +2 |
| ice | integer | used |  | atm_physics.cpp, um_ukca_init.cpp +1 |
| lake | integer | used |  | um_ukca_init.cpp, jules_surface_types_mod.hpp |
| ndl_leaf | integer | used |  | jules_exp.cpp, um_ukca_init.cpp +2 |
| nnvg | integer | used |  | jules_control_init_mod.hpp, jules_surface_types_mod.hpp |
| npft | integer | used |  | jules_exp.cpp, jules_control_init_mod.hpp +3 |
| shrub | integer | used |  | jules_exp.cpp, um_ukca_init.cpp +2 |
| soil | integer | used |  | um_ukca_init.cpp, jules_surface_types_mod.hpp |
| urban | integer | used |  | atm_physics.cpp, um_ukca_init.cpp +1 |
| urban_canyon | integer | used |  | atm_physics.cpp, jules_surface_types_mod.hpp |
| urban_roof | integer | used |  | jules_surface_types_mod.hpp |

### &jules_urban

| option | type | port | note | read in |
|---|---|---|---|---|
| anthrop_heat_scale | real | used |  | jules_urban_mod.hpp |
| l_moruses_albedo | logical | used |  | jules_urban_mod.hpp, jules_albedo_mod.hpp |
| l_moruses_emissivity | logical | used |  | process_urban.cpp, lw_rad_tile.cpp +1 |
| l_moruses_rough | logical | used |  | jules_urban_mod.hpp |
| l_moruses_storage | logical | used |  | jules_urban_mod.hpp |
| l_moruses_storage_thin | logical | used |  | jules_urban_mod.hpp |

### &jules_vegetation

| option | type | port | note | read in |
|---|---|---|---|---|
| can_rad_mod | enumeration | used |  | jules_vegetation_mod.hpp |
| l_bvoc_emis | logical | used |  | jules_vegetation_mod.hpp |
| l_inferno | logical | no effect | INFERNO: LFRic discards what it works out (fire_vars is local to jules_extra), and `l_trif_fire` acts in TRIFFID only, which is refused | jules_vegetation_mod.hpp |
| l_limit_canhc | logical | used |  | jules_vegetation_mod.hpp |
| l_o3_damage | logical | used |  | jules_vegetation_mod.hpp |
| l_spec_veg_z0 | logical | used |  | stochastic_physics.cpp, jules_vegetation_mod.hpp |
| l_sugar | logical | used |  | jules_vegetation_mod.hpp |
| l_trif_fire | logical | no effect | INFERNO: LFRic discards what it works out (fire_vars is local to jules_extra), and `l_trif_fire` acts in TRIFFID only, which is refused | jules_vegetation_mod.hpp |
| l_use_pft_psi | logical | used |  | jules_vegetation_mod.hpp |
| photo_model | enumeration | used |  | jules_vegetation_mod.hpp |
| stomata_model | enumeration | used |  | jules_vegetation_mod.hpp |

### &logging

| option | type | port | note | read in |
|---|---|---|---|---|
| log_to_rank_zero_only | logical | no effect | timers, counters and log |  |
| run_log_level | enumeration | used |  | config.cpp |

### &microphysics

| option | type | port | note | read in |
|---|---|---|---|---|
| a_ratio_exp | real | used |  | mphys_inputs_mod.hpp |
| a_ratio_fac | real | used |  | mphys_inputs_mod.hpp |
| ai | real | used |  | mphys_inputs_mod.hpp |
| aut_qc | real | used |  | mphys_inputs_mod.hpp |
| c_r_correl | real | used |  | mphys_inputs_mod.hpp |
| casim_activation | enumeration | used |  | tracer_transport.cpp, atm_physics.cpp +2 |
| casim_cdnc_opt | enumeration | used |  | atm_physics.cpp, microphysics_config_mod.hpp |
| ci_input | real | used |  | mphys_inputs_mod.hpp |
| cic_input | real | used |  | mphys_inputs_mod.hpp |
| droplet_tpr | logical | used |  | stochastic_physics.cpp, casim_activate.cpp +1 |
| fcrit | real | used |  | mphys_inputs_mod.hpp |
| graupel_scheme | enumeration | used |  | gungho_model.cpp, lsp_precfrac_checks.cpp +1 |
| heavy_rain_evap_fac | real | used |  | mphys_inputs_mod.hpp |
| l_improve_precfrac_checks | logical | used |  | atm_physics.cpp, lsp_precfrac_checks.cpp +1 |
| l_mcr_precfrac | logical | used |  | checkpoint.cpp, tracer_transport.cpp +3 |
| l_proc_fluxes | logical | used |  | mphys_inputs_mod.hpp |
| microphysics_casim | logical | used |  | gungho_model.cpp, checkpoint.cpp +8 |
| mp_dz_scal | real | used |  | mphys_inputs_mod.hpp |
| ndrop_surf | real | used |  | casim_activate.cpp |
| nscalesf | real | used |  | mphys_inputs_mod.hpp |
| nsigmasf | real | used |  | mphys_inputs_mod.hpp |
| orog_block | logical | used |  | mphys_inputs_mod.hpp |
| orog_rain | logical | used |  | mphys_inputs_mod.hpp |
| orog_rime | logical | used |  | mphys_inputs_mod.hpp |
| prog_tnuc | logical | used |  | atm_physics.cpp, bl_exp.cpp +3 |
| qcl_rime | real | used |  | mphys_inputs_mod.hpp |
| shape_rime | logical | used |  | mphys_inputs_mod.hpp |
| turb_gen_mixph | logical | used |  | checkpoint.cpp, atm_physics.cpp +3 |
| update_precfrac_opt | enumeration | used |  | mphys_inputs_mod.hpp |
| z_surf | real | used |  | casim_activate.cpp |

### &mixed_solver

| option | type | port | note | read in |
|---|---|---|---|---|
| chebyshev_lmax | real | used |  | gungho_model.cpp |
| chebyshev_lmin | real | used |  | gungho_model.cpp |
| eliminate_variables | enumeration | used |  | gungho_model.cpp |
| fail_on_non_converged | logical | used |  | gravity_wave.cpp, gungho_model.cpp |
| gcrk | integer | used |  | gravity_wave.cpp, gungho_model.cpp |
| guess_np1 | logical | used |  | gungho_model.cpp |
| jacobi_relaxation | real | refused | only with the `jacobi` solver, refused |  |
| mixed_solver_a_tol | real | used |  | gungho_model.cpp |
| monitor_convergence | logical | used |  | gravity_wave.cpp, gungho_model.cpp |
| normalise | logical | used |  | gungho_model.cpp |
| reference_reset_time | real | used |  | gungho_model.cpp |
| si_maximum_iterations | integer | used |  | gravity_wave.cpp, gungho_model.cpp |
| si_method | enumeration | used | refuses cg, fgmres, gmres, jacobi | gravity_wave.cpp, gungho_model.cpp |
| si_preconditioner | enumeration | used |  | gravity_wave.cpp, gungho_model.cpp |
| si_tolerance | real | used |  | gravity_wave.cpp, gungho_model.cpp |
| split_w | logical | used |  | gungho_model.cpp |

### &mixing

| option | type | port | note | read in |
|---|---|---|---|---|
| conservative_diffusion | logical | used |  | gungho_model.cpp |
| density_weighted | logical | used |  | gungho_model.cpp |
| fullstress | logical | used |  | gungho_model.cpp, mixing_config_mod.hpp +1 |
| leonard_inc_ice | logical | used |  | atm_physics.cpp |
| leonard_inc_with_bl | logical | used |  | atm_physics.cpp |
| leonard_kl | real | used |  | atm_physics.cpp |
| leonard_term | logical | used |  | atm_physics.cpp, bl_imp2.cpp |
| leonard_tke | logical | used |  | atm_physics.cpp, hoc_init.hpp +1 |
| max_diff_factor | real | used |  | gungho_model.cpp, atm_physics.cpp |
| mix_factor | real | used |  | gungho_model.cpp, turb_diff_mod.hpp |
| smag_l_calc | enumeration | refused now | `use_geo` without the UM boundary layer (the refusal compared with `UseGeo`, which is not the option's value, so it never fired; ran as `UseDx`). With the boundary layer it is ported | gungho_model.cpp, mixing_config_mod.hpp |
| smagorinsky | logical | used |  | gungho_model.cpp, atm_physics.cpp +5 |
| viscosity | logical | used |  | gungho_model.cpp |
| viscosity_mu | real | used |  | gungho_model.cpp |

### &multigrid

| option | type | port | note | read in |
|---|---|---|---|---|
| chain_mesh_tags | character | used |  | gravity_wave.cpp, gungho_model.cpp |
| coarsen_multigrid_tiles | logical | no effect | tiling and partition shape |  |
| max_tiled_multigrid_level | integer | no effect | tiling and partition shape |  |
| multigrid_chain_nitems | integer | used |  | gravity_wave.cpp, gungho_model.cpp |
| n_coarsesmooth | integer | used |  | gravity_wave.cpp, gungho_model.cpp |
| n_postsmooth | integer | used |  | gravity_wave.cpp, gungho_model.cpp |
| n_presmooth | integer | used |  | gravity_wave.cpp, gungho_model.cpp |
| smooth_relaxation | real | used |  | gravity_wave.cpp, gungho_model.cpp |

### &multires_coupling

| option | type | port | note | read in |
|---|---|---|---|---|
| aerosol_mesh_name | character | used | with `coarse_rad_aerosol` or the coarse ancillaries; refused: the prime mesh itself (`read_aerosol_mesh`, since the aerosol mesh was ported, 2026-12-22) | gungho_model.cpp |
| coarse_aerosol_transport | logical | refused now | `.true.` (aerosol was transported on the prime mesh) | gungho_model.cpp |
| coarse_nudging | logical | used |  | gungho_model.cpp |
| coarse_rad_aerosol | logical | used |  | checkpoint.cpp, atm_physics.cpp |
| dynamics_mesh_name | character | not used by the Fortran |  |  |
| lowest_order_aero_flag | logical | used | with the aerosol mesh (`read_aerosol_mesh`, since the aerosol mesh was ported, 2026-12-22) | gungho_model.cpp |
| multires_coupling_mesh_tags | character | no effect | the list of meshes to make; the port makes those it needs |  |
| multires_coupling_mode | enumeration | not used by the Fortran |  |  |
| negative_correction | enumeration | refused | used by the reversible reconstruction only, which `read_aerosol_mesh` refuses (2026-12-22) | gungho_model.cpp |
| nudging_mesh_name | character | used |  | gungho_model.cpp |
| orography_mesh_name | character | refused now | a mesh other than the prime mesh, with orography | gungho_model.cpp |
| physics_mesh_name | character | not used by the Fortran |  |  |
| reconstruction | enumeration | used | with the aerosol mesh; refused: any but `simple` (`read_aerosol_mesh`, since the aerosol mesh was ported, 2026-12-22) | gungho_model.cpp |
| recovery_order | enumeration | used | with the aerosol mesh; refused: any but `linear` and `constant` (`read_aerosol_mesh`, since the aerosol mesh was ported, 2026-12-22) | gungho_model.cpp |

### &nudging

| option | type | port | note | read in |
|---|---|---|---|---|
| nudging_level_bottom | integer | used |  | gungho_model.cpp |
| nudging_level_taper_bottom | integer | used |  | gungho_model.cpp |
| nudging_level_taper_top | integer | used |  | gungho_model.cpp |
| nudging_level_top | integer | used |  | gungho_model.cpp |
| nudging_method | enumeration | used |  | gungho_model.cpp |
| nudging_min_tropopause_level | integer | used |  | gungho_model.cpp |
| nudging_relax_time_theta | real | used |  | gungho_model.cpp |
| nudging_relax_time_u | real | used |  | gungho_model.cpp |
| nudging_relax_time_v | real | used |  | gungho_model.cpp |
| nudging_source | enumeration | used |  | gungho_model.cpp |
| nudging_spinup_end | real | used |  | gungho_model.cpp |
| nudging_spinup_start | real | used |  | gungho_model.cpp |
| nudging_stop_time | real | used |  | gungho_model.cpp |
| num_ref_data_levels | integer | used |  | gungho_model.cpp |
| spectral_envelope_width | real | used |  | gungho_model.cpp |
| spectral_kmax | integer | used |  | gungho_model.cpp |
| spectral_kmin | integer | used |  | gungho_model.cpp |
| spectral_stencil_extent | integer | used |  | gungho_model.cpp |

### &orbit

| option | type | port | note | read in |
|---|---|---|---|---|
| arg_periapsis | real | used |  | orbit_config_mod.hpp |
| arg_periapsis_inc | real | used |  | orbit_config_mod.hpp |
| eccentricity | real | used |  | orbit_config_mod.hpp |
| eccentricity_inc | real | used |  | orbit_config_mod.hpp |
| elements | enumeration | used | refuses earth_secular_variation | orbit_config_mod.hpp |
| epoch | real | used |  | orbit_config_mod.hpp |
| fixed_azimuth_angle | real | refused | only with `spin` `fixed_sun`, refused (set_orbit) |  |
| fixed_zenith_angle | real | refused | only with `spin` `fixed_sun`, refused (set_orbit) |  |
| hour_angle | real | used |  | orbit_config_mod.hpp |
| hour_angle_inc | real | used |  | orbit_config_mod.hpp |
| mean_anomaly | real | used |  | orbit_config_mod.hpp |
| mean_anomaly_inc | real | used |  | orbit_config_mod.hpp |
| obliquity | real | used |  | orbit_config_mod.hpp |
| obliquity_inc | real | used |  | orbit_config_mod.hpp |
| observer_lat | real | used |  | orbit_config_mod.hpp |
| observer_lon | real | used |  | orbit_config_mod.hpp |
| semimajor_axis | real | used |  | orbit_config_mod.hpp |
| semimajor_axis_inc | real | used |  | orbit_config_mod.hpp |
| spin | enumeration | used | refuses fixed_sun | orbit_config_mod.hpp |

### &orographic_drag

| option | type | port | note | read in |
|---|---|---|---|---|
| cd_flow_blocking | real | used |  | orographic_drag_config_mod.hpp |
| fr_crit_gwd | real | used |  | orographic_drag_config_mod.hpp |
| fr_sat_gwd | real | used |  | orographic_drag_config_mod.hpp |
| gwd_scaling | real | used |  | orographic_drag_config_mod.hpp |
| include_moisture | enumeration | used |  | g_wave_input_mod.hpp |
| mountain_height_scaling | real | used |  | orographic_drag_config_mod.hpp |
| orographic_blocking_heating | logical | used |  | orographic_drag_config_mod.hpp |
| orographic_gwd_heating | logical | used |  | orographic_drag_config_mod.hpp |
| vertical_smoothing | logical | used |  | orographic_drag_config_mod.hpp |

### &orography

| option | type | port | note | read in |
|---|---|---|---|---|
| n_orog_smooth | integer | refused now | > 0 with the ancillary orography (was not smoothed) | gungho_model.cpp |
| orog_init_option | enumeration | used | refuses start_dump | gungho_model.cpp |
| orography_order | integer | used |  | gungho_model.cpp |
| profile | enumeration | used |  | gungho_model.cpp |
| w0_multigrid_mapping | logical | refused now | `.true.` for the ancillary orography with coarse nudging or the aerosol mesh (was mapped through W3), and with a multigrid chain (`ancil::map_surface_altitude_to_chain`). Elsewhere it has nothing to act on | gungho_model.cpp |

### &orography_agnesi_cartesian

| option | type | port | note | read in |
|---|---|---|---|---|
| direction | enumeration | used |  |  |
| half_width_x | real | used |  |  |
| half_width_y | real | used |  |  |
| mountain_height | real | used |  |  |
| x_centre | real | used |  |  |
| y_centre | real | used |  |  |

### &orography_agnesi_spherical

| option | type | port | note | read in |
|---|---|---|---|---|
| half_width | real | not used by the Fortran |  |  |
| lambda_centre | real | derived | worked out from other options |  |
| lambda_centre_dec | real | used |  |  |
| lambda_focus | real | derived | worked out from other options |  |
| lambda_focus_dec | real | not used by the Fortran |  |  |
| mountain_height | real | used |  |  |
| phi_centre | real | derived | worked out from other options |  |
| phi_centre_dec | real | used |  |  |
| phi_focus | real | derived | worked out from other options |  |
| phi_focus_dec | real | not used by the Fortran |  |  |

### &orography_bell_cartesian

| option | type | port | note | read in |
|---|---|---|---|---|
| direction | enumeration | used |  |  |
| half_width_x | real | used |  |  |
| half_width_y | real | used |  |  |
| mountain_height | real | used |  |  |
| x_centre | real | used |  |  |
| y_centre | real | used |  |  |

### &orography_bell_spherical

| option | type | port | note | read in |
|---|---|---|---|---|
| lambda_centre1 | real | used |  | gungho_model.cpp |
| lambda_centre2 | real | used |  | gungho_model.cpp |
| mountain_height | real | used |  | gungho_model.cpp |
| phi_centre1 | real | used |  | gungho_model.cpp |
| phi_centre2 | real | used |  | gungho_model.cpp |
| radius_lat | real | used |  | gungho_model.cpp |
| radius_lon | real | used |  | gungho_model.cpp |

### &orography_dcmip200_spherical

| option | type | port | note | read in |
|---|---|---|---|---|
| lambda_centre | real | derived | worked out from other options |  |
| lambda_centre_dec | real | used |  | gungho_model.cpp |
| mountain_height | real | used |  | gungho_model.cpp |
| osc_half_width | real | derived | worked out from other options |  |
| osc_half_width_dec | real | used |  | gungho_model.cpp |
| phi_centre | real | derived | worked out from other options |  |
| phi_centre_dec | real | used |  | gungho_model.cpp |
| radius | real | derived | worked out from other options |  |
| radius_dec | real | used |  | gungho_model.cpp |

### &orography_schar_cartesian

| option | type | port | note | read in |
|---|---|---|---|---|
| direction | enumeration | used |  |  |
| half_width_x | real | used |  |  |
| half_width_y | real | used |  |  |
| mountain_height | real | used |  |  |
| wavelength | real | used |  |  |
| x_centre | real | used |  |  |
| y_centre | real | used |  |  |

### &orography_schar_spherical

| option | type | port | note | read in |
|---|---|---|---|---|
| half_width | real | not used by the Fortran |  |  |
| lambda_centre | real | derived | worked out from other options |  |
| lambda_centre_dec | real | used |  |  |
| mountain_height | real | used |  |  |
| phi_centre | real | derived | worked out from other options |  |
| phi_centre_dec | real | used |  |  |
| wavelength | real | used |  |  |

### &partitioning

| option | type | port | note | read in |
|---|---|---|---|---|
| generate_inner_halos | logical | used |  | config.cpp |
| inner_halo_tiles | logical | no effect | tiling and partition shape |  |
| panel_decomposition | enumeration | used | refuses any but auto, row | config.cpp |
| panel_xproc | integer | no effect | tiling and partition shape |  |
| panel_yproc | integer | no effect | tiling and partition shape |  |
| partitioner | enumeration | used |  | config.cpp |
| tile_size_x | integer | no effect | tiling and partition shape |  |
| tile_size_y | integer | no effect | tiling and partition shape |  |

### &physics

| option | type | port | note | read in |
|---|---|---|---|---|
| bl_segment | integer | no effect | segment size | tuning_segments_mod.hpp |
| blayer_placement | enumeration | used | refuses slow, b4conv | atm_physics.cpp |
| configure_segments | logical | no effect | segment size | tuning_segments_mod_soc.hpp, tuning_segments_mod.hpp |
| conv_gr_segment | integer | no effect | segment size | tuning_segments_mod.hpp |
| convection_placement | enumeration | used | refuses slow | atm_physics.cpp |
| electric_placement | enumeration | used | refuses post_mphys | atm_physics.cpp |
| evap_condense_placement | enumeration | used | refuses slow | gungho_model.cpp |
| gw_segment | integer | no effect | segment size | atm_physics.cpp |
| limit_drag_incs | logical | used |  | atm_physics.cpp |
| lowest_level | enumeration | used |  | bl_imp2.cpp |
| ls_ppn_segment | integer | no effect | segment size | tuning_segments_mod.hpp |
| lw_inc_segment_limit | integer | no effect | segment size | tuning_segments_mod_soc.hpp |
| lw_segment_limit | integer | no effect | segment size | tuning_segments_mod_soc.hpp |
| microphysics_placement | enumeration | no effect | one value only |  |
| orographic_drag_placement | enumeration | used |  | atm_physics.cpp |
| pmsl_halo_calcs | logical | no effect | output only |  |
| radiation_placement | enumeration | used |  | atm_physics.cpp |
| sample_physics_scalars | logical | used |  | gungho_model.cpp |
| sample_physics_winds | logical | used |  | gungho_model.cpp |
| sample_physics_winds_correction | logical | used |  | gungho_model.cpp |
| smagorinsky_placement | enumeration | used |  | gungho_model.cpp |
| spectral_gwd_placement | enumeration | used |  | atm_physics.cpp |
| stochastic_physics_placement | enumeration | used |  | gungho_model.cpp |
| sw_inc_segment_limit | integer | no effect | segment size | tuning_segments_mod_soc.hpp |
| sw_segment_limit | integer | no effect | segment size | tuning_segments_mod_soc.hpp |
| ussp_segment | integer | no effect | segment size |  |

### &planet

| option | type | port | note | read in |
|---|---|---|---|---|
| cp | real | used |  | gravity_wave.cpp, gungho_model.cpp +3 |
| cv | real | derived | worked out from other options |  |
| epsilon | real | derived | worked out from other options |  |
| gravity | real | used |  | gravity_wave.cpp, gungho_model.cpp +4 |
| kappa | real | derived | worked out from other options | atm_physics.cpp |
| omega | real | used |  | gungho_model.cpp, planet_constants_mod.hpp |
| one_over_kappa | real | derived | worked out from other options |  |
| p_zero | real | used |  | gravity_wave.cpp, gungho_model.cpp +3 |
| rd | real | used |  | gravity_wave.cpp, gungho_model.cpp +1 |
| recip_epsilon | real | derived | worked out from other options |  |
| scaled_omega | real | derived | worked out from other options |  |
| scaled_radius | real | derived | worked out from other options |  |
| scaling_factor | real | used |  | gravity_wave.cpp, gungho_model.cpp +1 |

### &radiation

| option | type | port | note | read in |
|---|---|---|---|---|
| cloud_entrapment | enumeration | used |  | radiation_config_mod_all.hpp |
| cloud_inhomogeneity | enumeration | used |  | radiation_config_mod_all.hpp |
| cloud_overlap | enumeration | used |  | radiation_config_mod_all.hpp |
| cloud_representation | enumeration | used |  | checkpoint.cpp, atm_physics.cpp +1 |
| cloud_vertical_decorr | real | used |  | radiation_config_mod_all.hpp |
| constant_droplet_effective_radius | real | used |  | radiation_config_mod_all.hpp |
| droplet_effective_radius | enumeration | used |  | radiation_config_mod_all.hpp |
| i_cloud_ice_type_lw | integer | used |  | radiation_config_mod_all.hpp |
| i_cloud_ice_type_lwinc | integer | used |  | radiation_config_mod_all.hpp |
| i_cloud_ice_type_sw | integer | used |  | radiation_config_mod_all.hpp |
| i_cloud_ice_type_swinc | integer | used |  | radiation_config_mod_all.hpp |
| i_cloud_liq_type_lw | integer | used |  | radiation_config_mod_all.hpp |
| i_cloud_liq_type_lwinc | integer | used |  | radiation_config_mod_all.hpp |
| i_cloud_liq_type_sw | integer | used |  | radiation_config_mod_all.hpp |
| i_cloud_liq_type_swinc | integer | used |  | radiation_config_mod_all.hpp |
| l_inc_radstep | logical | used |  | checkpoint.cpp, atm_physics.cpp +1 |
| l_planet_grey_surface | logical | used |  | gungho_model.cpp, atm_physics.cpp +1 |
| l_rayleigh_sw | logical | used |  | radiation_config_mod_all.hpp |
| l_trans_zen_correction | logical | used |  | radiation_config_mod_all.hpp |
| liu_aparam | real | used |  | radiation_config_mod_all.hpp |
| liu_bparam | real | used |  | radiation_config_mod_all.hpp |
| mcica_data_file | character | used |  | radiation_config_mod_all.hpp |
| n_horiz_ang | integer | used |  | ancil_fill.cpp, atm_physics.cpp +2 |
| n_horiz_layer | integer | used |  | ancil_fill.cpp, atm_physics.cpp +2 |
| n_inc_radstep | integer | used |  | atm_physics.cpp, radiation_config_mod_all.hpp |
| n_radstep | integer | used |  | checkpoint.cpp, atm_physics.cpp +4 |
| planet_albedo | real | used |  | atm_physics.cpp, radiation_config_mod_all.hpp |
| planet_emissivity | real | used |  | atm_physics.cpp, radiation_config_mod_all.hpp |
| scatter_method_lw | enumeration | used |  | radiation_config_mod_all.hpp |
| scatter_method_lwinc | enumeration | used |  | radiation_config_mod_all.hpp |
| spectral_file_lw | character | used |  | radiation_config_mod_all.hpp |
| spectral_file_lwinc | character | used |  | radiation_config_mod_all.hpp |
| spectral_file_sw | character | used |  | radiation_config_mod_all.hpp |
| spectral_file_swinc | character | used |  | radiation_config_mod_all.hpp |
| topography | enumeration | used |  | ancil_fill.cpp, checkpoint.cpp +3 |

### &radiative_gases

| option | type | port | note | read in |
|---|---|---|---|---|
| cfc113_clim_fcg_levls | real | used |  | radiative_gases_config_mod.hpp |
| cfc113_clim_fcg_nyears | integer | used |  | radiative_gases_config_mod.hpp |
| cfc113_clim_fcg_rates | real | used |  | radiative_gases_config_mod.hpp |
| cfc113_clim_fcg_years | integer | used |  | radiative_gases_config_mod.hpp |
| cfc113_mix_ratio | real | used |  | radiative_gases_config_mod.hpp |
| cfc113_rad_opt | enumeration | used |  | radiative_gases_config_mod.hpp |
| cfc11_clim_fcg_levls | real | used |  | radiative_gases_config_mod.hpp |
| cfc11_clim_fcg_nyears | integer | used |  | radiative_gases_config_mod.hpp |
| cfc11_clim_fcg_rates | real | used |  | radiative_gases_config_mod.hpp |
| cfc11_clim_fcg_years | integer | used |  | radiative_gases_config_mod.hpp |
| cfc11_mix_ratio | real | used |  | radiative_gases_config_mod.hpp |
| cfc11_rad_opt | enumeration | used |  | radiative_gases_config_mod.hpp |
| cfc12_clim_fcg_levls | real | used |  | radiative_gases_config_mod.hpp |
| cfc12_clim_fcg_nyears | integer | used |  | radiative_gases_config_mod.hpp |
| cfc12_clim_fcg_rates | real | used |  | radiative_gases_config_mod.hpp |
| cfc12_clim_fcg_years | integer | used |  | radiative_gases_config_mod.hpp |
| cfc12_mix_ratio | real | used |  | radiative_gases_config_mod.hpp |
| cfc12_rad_opt | enumeration | used |  | radiative_gases_config_mod.hpp |
| ch4_clim_fcg_levls | real | used |  | radiative_gases_config_mod.hpp |
| ch4_clim_fcg_nyears | integer | used |  | radiative_gases_config_mod.hpp |
| ch4_clim_fcg_rates | real | used |  | radiative_gases_config_mod.hpp |
| ch4_clim_fcg_years | integer | used |  | radiative_gases_config_mod.hpp |
| ch4_mix_ratio | real | used |  | radiative_gases_config_mod.hpp |
| ch4_rad_opt | enumeration | used |  | radiative_gases_config_mod.hpp |
| co2_clim_fcg_levls | real | used |  | radiative_gases_config_mod.hpp |
| co2_clim_fcg_nyears | integer | used |  | radiative_gases_config_mod.hpp |
| co2_clim_fcg_rates | real | used |  | radiative_gases_config_mod.hpp |
| co2_clim_fcg_years | integer | used |  | radiative_gases_config_mod.hpp |
| co2_mix_ratio | real | used |  | radiative_gases_config_mod.hpp, gas_calc_all_mod.hpp |
| co2_rad_opt | enumeration | used |  | radiative_gases_config_mod.hpp, gas_calc_all_mod.hpp |
| co_clim_fcg_levls | real | used |  | radiative_gases_config_mod.hpp |
| co_clim_fcg_nyears | integer | used |  | radiative_gases_config_mod.hpp |
| co_clim_fcg_rates | real | used |  | radiative_gases_config_mod.hpp |
| co_clim_fcg_years | integer | used |  | radiative_gases_config_mod.hpp |
| co_mix_ratio | real | used |  | radiative_gases_config_mod.hpp |
| co_rad_opt | enumeration | used |  | radiative_gases_config_mod.hpp |
| cs_clim_fcg_levls | real | used |  | radiative_gases_config_mod.hpp |
| cs_clim_fcg_nyears | integer | used |  | radiative_gases_config_mod.hpp |
| cs_clim_fcg_rates | real | used |  | radiative_gases_config_mod.hpp |
| cs_clim_fcg_years | integer | used |  | radiative_gases_config_mod.hpp |
| cs_mix_ratio | real | used |  | radiative_gases_config_mod.hpp |
| cs_rad_opt | enumeration | used |  | radiative_gases_config_mod.hpp |
| h2_clim_fcg_levls | real | used |  | radiative_gases_config_mod.hpp |
| h2_clim_fcg_nyears | integer | used |  | radiative_gases_config_mod.hpp |
| h2_clim_fcg_rates | real | used |  | radiative_gases_config_mod.hpp |
| h2_clim_fcg_years | integer | used |  | radiative_gases_config_mod.hpp |
| h2_mix_ratio | real | used |  | radiative_gases_config_mod.hpp |
| h2_rad_opt | enumeration | used |  | radiative_gases_config_mod.hpp |
| h2o_clim_fcg_levls | real | used |  | radiative_gases_config_mod.hpp |
| h2o_clim_fcg_nyears | integer | used |  | radiative_gases_config_mod.hpp |
| h2o_clim_fcg_rates | real | used |  | radiative_gases_config_mod.hpp |
| h2o_clim_fcg_years | integer | used |  | radiative_gases_config_mod.hpp |
| h2o_mix_ratio | real | used |  | radiative_gases_config_mod.hpp |
| h2o_rad_opt | enumeration | used |  | checkpoint.cpp, atm_physics.cpp +1 |
| hcfc22_clim_fcg_levls | real | used |  | radiative_gases_config_mod.hpp |
| hcfc22_clim_fcg_nyears | integer | used |  | radiative_gases_config_mod.hpp |
| hcfc22_clim_fcg_rates | real | used |  | radiative_gases_config_mod.hpp |
| hcfc22_clim_fcg_years | integer | used |  | radiative_gases_config_mod.hpp |
| hcfc22_mix_ratio | real | used |  | radiative_gases_config_mod.hpp |
| hcfc22_rad_opt | enumeration | used |  | radiative_gases_config_mod.hpp |
| hcn_clim_fcg_levls | real | used |  | radiative_gases_config_mod.hpp |
| hcn_clim_fcg_nyears | integer | used |  | radiative_gases_config_mod.hpp |
| hcn_clim_fcg_rates | real | used |  | radiative_gases_config_mod.hpp |
| hcn_clim_fcg_years | integer | used |  | radiative_gases_config_mod.hpp |
| hcn_mix_ratio | real | used |  | radiative_gases_config_mod.hpp |
| hcn_rad_opt | enumeration | used |  | radiative_gases_config_mod.hpp |
| he_clim_fcg_levls | real | used |  | radiative_gases_config_mod.hpp |
| he_clim_fcg_nyears | integer | used |  | radiative_gases_config_mod.hpp |
| he_clim_fcg_rates | real | used |  | radiative_gases_config_mod.hpp |
| he_clim_fcg_years | integer | used |  | radiative_gases_config_mod.hpp |
| he_mix_ratio | real | used |  | radiative_gases_config_mod.hpp |
| he_rad_opt | enumeration | used |  | radiative_gases_config_mod.hpp |
| hfc134a_clim_fcg_levls | real | used |  | radiative_gases_config_mod.hpp |
| hfc134a_clim_fcg_nyears | integer | used |  | radiative_gases_config_mod.hpp |
| hfc134a_clim_fcg_rates | real | used |  | radiative_gases_config_mod.hpp |
| hfc134a_clim_fcg_years | integer | used |  | radiative_gases_config_mod.hpp |
| hfc134a_mix_ratio | real | used |  | radiative_gases_config_mod.hpp |
| hfc134a_rad_opt | enumeration | used |  | radiative_gases_config_mod.hpp |
| k_clim_fcg_levls | real | used |  | radiative_gases_config_mod.hpp |
| k_clim_fcg_nyears | integer | used |  | radiative_gases_config_mod.hpp |
| k_clim_fcg_rates | real | used |  | radiative_gases_config_mod.hpp |
| k_clim_fcg_years | integer | used |  | radiative_gases_config_mod.hpp |
| k_mix_ratio | real | used |  | radiative_gases_config_mod.hpp |
| k_rad_opt | enumeration | used |  | radiative_gases_config_mod.hpp |
| l_cts_fcg_rates | logical | refused | only with a rate of change (`*_clim_fcg_rates` > 0), refused | radiative_gases_config_mod.hpp |
| li_clim_fcg_levls | real | used |  | radiative_gases_config_mod.hpp |
| li_clim_fcg_nyears | integer | used |  | radiative_gases_config_mod.hpp |
| li_clim_fcg_rates | real | used |  | radiative_gases_config_mod.hpp |
| li_clim_fcg_years | integer | used |  | radiative_gases_config_mod.hpp |
| li_mix_ratio | real | used |  | radiative_gases_config_mod.hpp |
| li_rad_opt | enumeration | used |  | radiative_gases_config_mod.hpp |
| n2_clim_fcg_levls | real | used |  | radiative_gases_config_mod.hpp |
| n2_clim_fcg_nyears | integer | used |  | radiative_gases_config_mod.hpp |
| n2_clim_fcg_rates | real | used |  | radiative_gases_config_mod.hpp |
| n2_clim_fcg_years | integer | used |  | radiative_gases_config_mod.hpp |
| n2_mix_ratio | real | used |  | radiative_gases_config_mod.hpp |
| n2_rad_opt | enumeration | used |  | radiative_gases_config_mod.hpp |
| n2o_clim_fcg_levls | real | used |  | radiative_gases_config_mod.hpp |
| n2o_clim_fcg_nyears | integer | used |  | radiative_gases_config_mod.hpp |
| n2o_clim_fcg_rates | real | used |  | radiative_gases_config_mod.hpp |
| n2o_clim_fcg_years | integer | used |  | radiative_gases_config_mod.hpp |
| n2o_mix_ratio | real | used |  | radiative_gases_config_mod.hpp |
| n2o_rad_opt | enumeration | used |  | radiative_gases_config_mod.hpp |
| na_clim_fcg_levls | real | used |  | radiative_gases_config_mod.hpp |
| na_clim_fcg_nyears | integer | used |  | radiative_gases_config_mod.hpp |
| na_clim_fcg_rates | real | used |  | radiative_gases_config_mod.hpp |
| na_clim_fcg_years | integer | used |  | radiative_gases_config_mod.hpp |
| na_mix_ratio | real | used |  | radiative_gases_config_mod.hpp |
| na_rad_opt | enumeration | used |  | radiative_gases_config_mod.hpp |
| nh3_clim_fcg_levls | real | used |  | radiative_gases_config_mod.hpp |
| nh3_clim_fcg_nyears | integer | used |  | radiative_gases_config_mod.hpp |
| nh3_clim_fcg_rates | real | used |  | radiative_gases_config_mod.hpp |
| nh3_clim_fcg_years | integer | used |  | radiative_gases_config_mod.hpp |
| nh3_mix_ratio | real | used |  | radiative_gases_config_mod.hpp |
| nh3_rad_opt | enumeration | used |  | radiative_gases_config_mod.hpp |
| o2_clim_fcg_levls | real | used |  | radiative_gases_config_mod.hpp |
| o2_clim_fcg_nyears | integer | used |  | radiative_gases_config_mod.hpp |
| o2_clim_fcg_rates | real | used |  | radiative_gases_config_mod.hpp |
| o2_clim_fcg_years | integer | used |  | radiative_gases_config_mod.hpp |
| o2_mix_ratio | real | used |  | radiative_gases_config_mod.hpp |
| o2_rad_opt | enumeration | used |  | radiative_gases_config_mod.hpp |
| o3_clim_fcg_levls | real | used |  | radiative_gases_config_mod.hpp |
| o3_clim_fcg_nyears | integer | used |  | radiative_gases_config_mod.hpp |
| o3_clim_fcg_rates | real | used |  | radiative_gases_config_mod.hpp |
| o3_clim_fcg_years | integer | used |  | radiative_gases_config_mod.hpp |
| o3_mix_ratio | real | used |  | radiative_gases_config_mod.hpp |
| o3_profile_data | real | used |  | profile_interp.cpp, radiative_gases_config_mod.hpp |
| o3_profile_heights | real | used |  | profile_interp.cpp, radiative_gases_config_mod.hpp |
| o3_profile_size | integer | used |  | profile_interp.cpp, radiative_gases_config_mod.hpp |
| o3_rad_opt | enumeration | used |  | checkpoint.cpp, atm_physics.cpp +1 |
| rb_clim_fcg_levls | real | used |  | radiative_gases_config_mod.hpp |
| rb_clim_fcg_nyears | integer | used |  | radiative_gases_config_mod.hpp |
| rb_clim_fcg_rates | real | used |  | radiative_gases_config_mod.hpp |
| rb_clim_fcg_years | integer | used |  | radiative_gases_config_mod.hpp |
| rb_mix_ratio | real | used |  | radiative_gases_config_mod.hpp |
| rb_rad_opt | enumeration | used |  | radiative_gases_config_mod.hpp |
| so2_clim_fcg_levls | real | used |  | radiative_gases_config_mod.hpp |
| so2_clim_fcg_nyears | integer | used |  | radiative_gases_config_mod.hpp |
| so2_clim_fcg_rates | real | used |  | radiative_gases_config_mod.hpp |
| so2_clim_fcg_years | integer | used |  | radiative_gases_config_mod.hpp |
| so2_mix_ratio | real | used |  | radiative_gases_config_mod.hpp |
| so2_rad_opt | enumeration | used |  | atm_physics.cpp, radiative_gases_config_mod.hpp |
| tio_clim_fcg_levls | real | used |  | radiative_gases_config_mod.hpp |
| tio_clim_fcg_nyears | integer | used |  | radiative_gases_config_mod.hpp |
| tio_clim_fcg_rates | real | used |  | radiative_gases_config_mod.hpp |
| tio_clim_fcg_years | integer | used |  | radiative_gases_config_mod.hpp |
| tio_mix_ratio | real | used |  | radiative_gases_config_mod.hpp |
| tio_rad_opt | enumeration | used |  | radiative_gases_config_mod.hpp |
| vo_clim_fcg_levls | real | used |  | radiative_gases_config_mod.hpp |
| vo_clim_fcg_nyears | integer | used |  | radiative_gases_config_mod.hpp |
| vo_clim_fcg_rates | real | used |  | radiative_gases_config_mod.hpp |
| vo_clim_fcg_years | integer | used |  | radiative_gases_config_mod.hpp |
| vo_mix_ratio | real | used |  | radiative_gases_config_mod.hpp |
| vo_rad_opt | enumeration | used |  | radiative_gases_config_mod.hpp |

### &section_choice

| option | type | port | note | read in |
|---|---|---|---|---|
| aerosol | enumeration | used |  | ancil_fill.cpp, start_dump.cpp +11 |
| boundary_layer | enumeration | used |  | gungho_model.cpp, checkpoint.cpp +1 |
| chemistry | enumeration | used |  | ancil_fill.cpp, start_dump.cpp +5 |
| cloud | enumeration | used |  | gungho_model.cpp, checkpoint.cpp +5 |
| convection | enumeration | used |  | gungho_model.cpp, checkpoint.cpp +5 |
| dynamics | enumeration | used |  | gungho_model.cpp |
| electric | enumeration | used |  | gungho_model.cpp, checkpoint.cpp +1 |
| external_forcing | logical | used |  | gungho_model.cpp, atm_physics.cpp |
| iau | logical | used |  | gungho_model.cpp |
| iau_sst | logical | used |  | gungho_model.cpp, checkpoint.cpp |
| iau_surf | logical | used |  | gungho_model.cpp |
| methane_oxidation | logical | used |  | atm_physics.cpp |
| microphysics | enumeration | used |  | gungho_model.cpp, checkpoint.cpp +5 |
| orographic_drag | enumeration | used |  | gungho_model.cpp, checkpoint.cpp +2 |
| radiation | enumeration | used |  | ancil_fill.cpp, gungho_model.cpp +3 |
| spectral_gwd | enumeration | used |  | gungho_model.cpp, checkpoint.cpp +2 |
| stochastic_physics | enumeration | used |  | gungho_model.cpp, checkpoint.cpp +2 |
| surface | enumeration | used |  | ancil_fill.cpp, gungho_model.cpp +7 |

### &solver

| option | type | port | note | read in |
|---|---|---|---|---|
| fail_on_non_converged | logical | used |  | gravity_wave.cpp, gungho_model.cpp |
| gcrk | integer | used |  | gravity_wave.cpp, gungho_model.cpp |
| jacobi_relaxation | real | refused | only with the `jacobi` solver, refused |  |
| maximum_iterations | integer | used |  | gravity_wave.cpp, gungho_model.cpp |
| method | enumeration | used |  | gravity_wave.cpp, gungho_model.cpp |
| monitor_convergence | logical | used |  | gravity_wave.cpp, gungho_model.cpp |
| preconditioner | enumeration | used |  | gravity_wave.cpp, gungho_model.cpp |
| tolerance | real | used |  | gravity_wave.cpp, gungho_model.cpp |

### &specified_surface

| option | type | port | note | read in |
|---|---|---|---|---|
| function_amplitude_e | real | refused | only with `sinusoidal` / `diurnal` fluxes, refused |  |
| function_amplitude_h | real | refused | only with `sinusoidal` / `diurnal` fluxes, refused |  |
| function_name_fluxes | enumeration | used | refuses diurnal, sinusoidal | atm_physics.cpp |
| function_name_sst | enumeration | used |  | atm_physics.cpp |
| function_period_e | real | refused | only with `sinusoidal` / `diurnal` fluxes, refused |  |
| function_period_h | real | refused | only with `sinusoidal` / `diurnal` fluxes, refused |  |
| function_phase_e | real | refused | only with `sinusoidal` / `diurnal` fluxes, refused |  |
| function_phase_h | real | refused | only with `sinusoidal` / `diurnal` fluxes, refused |  |
| internal_flux_method | enumeration | refused now, set by a suite task | `int_flux` with `l_planet_grey_surface` (1 task; was left out) | gungho_model.cpp |
| internal_flux_value | real | refused now, set by a suite task | goes with `int_flux` |  |
| length_of_day | real | refused | only with `sinusoidal` / `diurnal` fluxes, refused |  |
| profile_size | integer | used |  | gungho_model.cpp |
| profile_size_sst | integer | used |  | atm_physics.cpp |
| sea_surf_temps | real | used |  | atm_physics.cpp |
| specified_flux_e | real | used |  | atm_physics.cpp |
| specified_flux_h | real | used |  | atm_physics.cpp |
| surf_temp_forcing | enumeration | refused now, set by a suite task | `int_flux` with `l_planet_grey_surface` (1 task; was left out) | gungho_model.cpp, checkpoint.cpp +1 |
| time_data | real | used |  | atm_physics.cpp |
| time_data_sst | real | used |  | atm_physics.cpp |
| time_of_max_flux | real | refused | only with `sinusoidal` / `diurnal` fluxes, refused |  |
| time_units | enumeration | used |  | atm_physics.cpp |
| time_units_sst | enumeration | used |  | atm_physics.cpp |

### &spectral_gwd

| option | type | port | note | read in |
|---|---|---|---|---|
| add_cgw | logical | used |  | checkpoint.cpp, g_wave_input_mod.hpp |
| cgw_scale_factor | real | used |  | g_wave_input_mod.hpp |
| ussp_heating | logical | used |  | spectral_gwd.cpp |
| ussp_launch_factor | real | used |  | g_wave_input_mod.hpp |
| wavelstar | real | used |  | g_wave_input_mod.hpp |

### &star

| option | type | port | note | read in |
|---|---|---|---|---|
| stellar_constant | real | used |  | star_config_mod.hpp |
| stellar_radius | real | not used by the Fortran |  |  |

### &stochastic_physics

| option | type | port | note | read in |
|---|---|---|---|---|
| blpert_add_vertical_shape | logical | used |  | stochastic_physics.cpp |
| blpert_decorrelation_time | real | used |  | stochastic_physics.cpp |
| blpert_height_bottom | real | used |  | stochastic_physics.cpp |
| blpert_height_top | real | used |  | stochastic_physics.cpp |
| blpert_max_magnitude | real | used |  | stochastic_physics.cpp |
| blpert_mesh_name | character | used |  | stochastic_physics.cpp |
| blpert_noncumulus_points | logical | used |  | stochastic_physics.cpp |
| blpert_npts_from_edge | integer | used |  | stochastic_physics.cpp |
| blpert_only_near_edge | logical | used |  | stochastic_physics.cpp |
| blpert_time_correlation | logical | used |  | stochastic_physics.cpp |
| blpert_type | enumeration | used |  | checkpoint.cpp, stochastic_physics.cpp +1 |
| ens_memb | integer | used |  | stochastic_physics.cpp |
| rp_bl_a_ent_1 | real | used |  | stochastic_physics.cpp |
| rp_bl_a_ent_shr | real | used |  | stochastic_physics.cpp |
| rp_bl_a_ent_shr_max | real | used |  | stochastic_physics.cpp |
| rp_bl_cbl_mix_fac | real | used |  | stochastic_physics.cpp |
| rp_bl_cld_top_diffusion | real | used |  | stochastic_physics.cpp |
| rp_bl_min_mix_length | real | used |  | stochastic_physics.cpp |
| rp_bl_neutral_mix_length | real | used |  | stochastic_physics.cpp |
| rp_bl_ricrit | real | used |  | stochastic_physics.cpp |
| rp_bl_smag_coef | real | used |  | stochastic_physics.cpp |
| rp_bl_stable_ri_coef | real | used |  | stochastic_physics.cpp |
| rp_callfreq | integer | used |  | stochastic_physics.cpp |
| rp_cycle_in | logical | used |  | stochastic_physics.cpp |
| rp_cycle_out | logical | used |  | stochastic_physics.cpp |
| rp_cycle_tm | integer | refused | only with the random parameters' rp_cycle or l_urban2t, both refused with them |  |
| rp_decorr_ts | real | used |  | stochastic_physics.cpp |
| rp_lsfc_alnir | real | used |  | stochastic_physics.cpp |
| rp_lsfc_alnir_max | real | used |  | stochastic_physics.cpp |
| rp_lsfc_alnir_min | real | used |  | stochastic_physics.cpp |
| rp_lsfc_alpar | real | used |  | stochastic_physics.cpp |
| rp_lsfc_alpar_max | real | used |  | stochastic_physics.cpp |
| rp_lsfc_alpar_min | real | used |  | stochastic_physics.cpp |
| rp_lsfc_lai_mult | real | used |  | stochastic_physics.cpp |
| rp_lsfc_lai_mult_max | real | used |  | stochastic_physics.cpp |
| rp_lsfc_lai_mult_min | real | used |  | stochastic_physics.cpp |
| rp_lsfc_omega | real | used |  | stochastic_physics.cpp |
| rp_lsfc_omega_max | real | used |  | stochastic_physics.cpp |
| rp_lsfc_omega_min | real | used |  | stochastic_physics.cpp |
| rp_lsfc_omnir | real | used |  | stochastic_physics.cpp |
| rp_lsfc_omnir_max | real | used |  | stochastic_physics.cpp |
| rp_lsfc_omnir_min | real | used |  | stochastic_physics.cpp |
| rp_lsfc_orog_drag_param | real | used |  | stochastic_physics.cpp |
| rp_lsfc_z0_soil | real | used |  | stochastic_physics.cpp |
| rp_lsfc_z0_urban_mult | real | refused | only with the random parameters' rp_cycle or l_urban2t, both refused with them |  |
| rp_lsfc_z0hm_pft | real | used |  | stochastic_physics.cpp |
| rp_lsfc_z0hm_pft_max | real | used |  | stochastic_physics.cpp |
| rp_lsfc_z0hm_pft_min | real | used |  | stochastic_physics.cpp |
| rp_lsfc_z0hm_soil | real | used |  | stochastic_physics.cpp |
| rp_lsfc_z0v | real | used |  | stochastic_physics.cpp |
| rp_lsfc_z0v_max | real | used |  | stochastic_physics.cpp |
| rp_lsfc_z0v_min | real | used |  | stochastic_physics.cpp |
| rp_mp_ci | real | used |  | stochastic_physics.cpp |
| rp_mp_fxd_cld_num | real | used |  | stochastic_physics.cpp |
| rp_mp_ice_fspd | real | used |  | stochastic_physics.cpp |
| rp_mp_mp_czero | real | used |  | stochastic_physics.cpp |
| rp_mp_mpof | real | used |  | stochastic_physics.cpp |
| rp_mp_ndrop_surf | real | used |  | stochastic_physics.cpp |
| rp_mp_snow_fspd | real | used |  | stochastic_physics.cpp |
| rp_ran_max | integer | used |  | stochastic_physics.cpp |
| skeb_add_increments | logical | used |  | stochastic_physics.cpp |
| skeb_br | real | used |  | stochastic_physics.cpp |
| skeb_convective_dissipation | logical | used |  | stochastic_physics.cpp |
| skeb_convective_dissipation_factor | real | used |  | stochastic_physics.cpp |
| skeb_convective_dissipation_modulation | logical | used |  | stochastic_physics.cpp |
| skeb_decorrelation_time | real | used |  | stochastic_physics.cpp |
| skeb_div_du | enumeration | used |  | stochastic_physics.cpp |
| skeb_level_bottom | integer | used |  | stochastic_physics.cpp, stph.cpp |
| skeb_level_bottom_cap | integer | used |  | stochastic_physics.cpp, stph.cpp |
| skeb_level_top | integer | used |  | stochastic_physics.cpp, stph.cpp |
| skeb_n_smoothing_iters | integer | used |  | stochastic_physics.cpp |
| skeb_numerical_dissipation | enumeration | used |  | stochastic_physics.cpp |
| skeb_numerical_dissipation_factor | real | used |  | stochastic_physics.cpp |
| skeb_rot_du | enumeration | used |  | stochastic_physics.cpp |
| skeb_total_backscatter | real | used |  | stochastic_physics.cpp |
| spt_add_increments | logical | used |  | stochastic_physics.cpp |
| spt_convection_cfl_limit | logical | used |  | stochastic_physics.cpp |
| spt_decorrelation_time | real | used |  | stochastic_physics.cpp |
| spt_level_begin_tapering_bottom | integer | used |  | stochastic_physics.cpp, stph.cpp |
| spt_level_begin_tapering_top | integer | used |  | stochastic_physics.cpp, stph.cpp |
| spt_level_bottom | integer | used |  | stochastic_physics.cpp, stph.cpp |
| spt_level_top | integer | used |  | stochastic_physics.cpp, stph.cpp |
| spt_moisture_conservation | logical | used |  | stochastic_physics.cpp, stph.cpp |
| spt_mse_conservation | logical | used |  | stochastic_physics.cpp, stph.cpp |
| spt_n_smoothing_iters | integer | used |  | stochastic_physics.cpp |
| spt_orog_forcing_pattern_thresh | real | used |  | stochastic_physics.cpp, stph.cpp |
| spt_stddev_convection | real | used |  | stochastic_physics.cpp |
| spt_stddev_microphysics | real | used |  | stochastic_physics.cpp |
| spt_stddev_orog_thres | real | used |  | stochastic_physics.cpp, stph.cpp |
| spt_stddev_radiation | real | used |  | stochastic_physics.cpp |
| spt_use_convection | logical | used |  | stochastic_physics.cpp |
| spt_use_microphysics | logical | used |  | stochastic_physics.cpp |
| spt_use_radiation | logical | used |  | stochastic_physics.cpp |
| stph_n_max | integer | used |  | stochastic_physics.cpp, atm_physics.cpp +1 |
| stph_n_min | integer | used |  | stochastic_physics.cpp, stph.cpp |
| stph_spectral_dim | integer | derived | worked out from other options |  |
| use_random_parameters | logical | used |  | checkpoint.cpp, stochastic_physics.cpp |
| use_skeb | logical | used |  | checkpoint.cpp, stochastic_physics.cpp |
| use_spt | logical | used |  | checkpoint.cpp, stochastic_physics.cpp |

### &surface

| option | type | port | note | read in |
|---|---|---|---|---|
| check_soilm_negatives | logical | used |  | atm_physics.cpp |
| emis_method_sea | enumeration | used |  | surface_config_mod.hpp |
| emis_method_soil | enumeration | used |  | surface_config_mod.hpp |
| lake_water_conservation | logical | used |  | atm_physics.cpp |

### &temp_tend_data

| option | type | port | note | read in |
|---|---|---|---|---|
| coordinate | enumeration | used |  | gungho_model.cpp, profile_interp.cpp |
| heights | real | used |  | gungho_model.cpp, profile_interp.cpp |
| number_heights | integer | used |  | gungho_model.cpp, profile_interp.cpp |
| number_times | integer | used |  | gungho_model.cpp, profile_interp.cpp |
| profile_data | real | used |  | gungho_model.cpp, profile_interp.cpp |
| times | real | used |  | gungho_model.cpp |

### &theta_relax

| option | type | port | note | read in |
|---|---|---|---|---|
| coordinate | enumeration | used |  | gungho_model.cpp, profile_interp.cpp |
| heights | real | used |  | gungho_model.cpp, profile_interp.cpp |
| number_heights | integer | used |  | gungho_model.cpp, profile_interp.cpp |
| number_times | integer | used |  | gungho_model.cpp, profile_interp.cpp |
| profile_data | real | used |  | gungho_model.cpp, profile_interp.cpp |
| times | real | used |  | gungho_model.cpp |
| timescale | real | used |  | gungho_model.cpp |

### &time

| option | type | port | note | read in |
|---|---|---|---|---|
| calendar | enumeration | used |  | config.cpp |
| calendar_origin | character | used |  | ancil_fill.cpp, atm_physics.cpp +4 |
| calendar_start | character | used |  | ancil_fill.cpp, stochastic_physics.cpp +4 |
| calendar_type | enumeration | refused now | `d360` with physics (the day of the year, the gas concentrations and the ancillary times were Gregorian) | gungho_model.cpp, config.cpp |
| timestep_end | character | used |  | config.cpp |
| timestep_start | character | used |  | config.cpp |

### &timestepping

| option | type | port | note | read in |
|---|---|---|---|---|
| alpha | real | used |  | gravity_wave.cpp, gungho_model.cpp |
| beta | real | derived | worked out from other options |  |
| dt | real | used |  | gravity_wave.cpp, gungho_model.cpp +10 |
| inner_iterations_bdf2 | integer | used |  | gungho_model.cpp |
| inner_iterations_si | integer | used |  | gungho_model.cpp |
| inner_iterations_tr | integer | used |  | gungho_model.cpp |
| method | enumeration | used |  | gravity_wave.cpp, gungho_model.cpp +1 |
| outer_iterations | integer | used |  | gungho_model.cpp, bl_imp_du.cpp +2 |
| runge_kutta_method | enumeration | used | refuses ssp5 | gungho_model.cpp |
| spinup_alpha | logical | refused now | `.true.` with `spinup_period` > 0 (ran with the namelist's alpha) | gungho_model.cpp |
| spinup_period | real | refused now | `.true.` with `spinup_period` > 0 (ran with the namelist's alpha) | gungho_model.cpp |
| tau_r | real | used |  | gungho_model.cpp |
| tau_t | real | used |  | gungho_model.cpp |
| tau_u | real | used |  | gungho_model.cpp |

### &transport

| option | type | port | note | read in |
|---|---|---|---|---|
| adjust_theta | logical | used |  | gungho_model.cpp |
| adjust_theta_above | real | used |  | gungho_model.cpp |
| adjust_tracer_equation | logical | refused | acts only when the Watkins step fails, where the port stops |  |
| adjust_vhv_wind | logical | used |  | gungho_model.cpp |
| ageofair_reset_level | integer | used |  | gungho_model.cpp |
| broken_w2_projection | logical | refused now | `.true.` without `native_w2_wind_transport` (ran as the Galerkin projection) | gungho_model.cpp |
| calculate_detj | enumeration | refused now | `averaged` with FFSL (ran as `upwind`; the method of lines refused it before) | gungho_model.cpp |
| cap_density_predictor | real | used |  | gungho_model.cpp |
| cfl_mol_1d_stab | real | used |  | gungho_model.cpp |
| cfl_mol_2d_stab | real | used |  | gungho_model.cpp |
| cfl_mol_3d_stab | real | used |  | gungho_model.cpp |
| cheap_update | logical | used |  | gungho_model.cpp |
| consistent_metric | logical | used |  | gungho_model.cpp |
| dep_pt_stencil_extent | integer | used |  | gungho_model.cpp |
| dry_field_name | character | used |  | gungho_model.cpp |
| enforce_min_value | logical | used |  | gungho_model.cpp |
| equation_form | integer | used |  | gungho_model.cpp |
| ffsl_inner_order | integer | used |  | gungho_model.cpp |
| ffsl_outer_order | integer | used |  | gungho_model.cpp |
| ffsl_splitting | integer | used |  | gungho_model.cpp |
| ffsl_unity_3d | logical | used |  | gungho_model.cpp |
| ffsl_vertical_order | integer | used |  | gungho_model.cpp |
| field_names | character | used |  | gungho_model.cpp |
| fv_horizontal_order | integer | used |  | gungho_model.cpp |
| fv_vertical_order | integer | used |  | gungho_model.cpp |
| horizontal_method | integer | used |  | gungho_model.cpp |
| horizontal_monotone | integer | used |  | gungho_model.cpp |
| log_space | logical | used |  | gungho_model.cpp |
| max_vert_cfl_calc | enumeration | used |  | gungho_model.cpp |
| min_val_abs_tol | real | refused | only with `min_val_method` `iterative`, refused with `enforce_min_value` |  |
| min_val_max_iterations | integer | refused | only with `min_val_method` `iterative`, refused with `enforce_min_value` |  |
| min_val_method | enumeration | used | refuses columnwise_fixer, iterative (with enforce_min_value) | gungho_model.cpp |
| min_value | real | used |  | gungho_model.cpp |
| native_w2_wind_transport | logical | used |  | gungho_model.cpp |
| oned_reconstruction | logical | used |  | gungho_model.cpp |
| operators | enumeration | used |  | gungho_model.cpp |
| panel_edge_high_order | logical | used |  | gungho_model.cpp |
| panel_edge_treatment | enumeration | used |  | gungho_model.cpp |
| profile_size | integer | used |  | gungho_model.cpp |
| reversible | logical | used |  | gungho_model.cpp |
| runge_kutta_method | enumeration | used |  | gungho_model.cpp |
| scheme | integer | used |  | gungho_model.cpp |
| si_outer_transport | enumeration | used |  | gungho_model.cpp |
| slice_order | enumeration | refused | only with the conservative semi-Lagrangian scheme, refused |  |
| special_edges_monotone | integer | used |  | gungho_model.cpp |
| splitting | integer | used |  | gungho_model.cpp |
| substep_transport | enumeration | used | refuses two, four; adaptive when it would substep | gungho_model.cpp |
| theta_dispersion_correction | logical | used |  | gungho_model.cpp |
| theta_variable | enumeration | used | refuses moist | gungho_model.cpp |
| transport_ageofair | logical | used |  | gungho_model.cpp |
| use_density_predictor | logical | used |  | gungho_model.cpp |
| vertical_method | integer | used |  | gungho_model.cpp |
| vertical_monotone | integer | used |  | gungho_model.cpp |
| vertical_monotone_order | integer | used |  | gungho_model.cpp |
| vertical_sl_order | enumeration | used | refuses cubic_hermite, quintic (where the cubic weights are used) | gungho_model.cpp |
| wind_mono_top | logical | used |  | gungho_model.cpp |
| wind_mono_top_depth | integer | used |  | gungho_model.cpp |

### &vapour_forcing

| option | type | port | note | read in |
|---|---|---|---|---|
| coordinate | enumeration | used | refuses pressure | gungho_model.cpp |
| heights | real | used |  | gungho_model.cpp |
| number_heights | integer | used |  | gungho_model.cpp |
| number_times | integer | used |  | gungho_model.cpp |
| profile_data | real | used |  | gungho_model.cpp |
| times | real | used |  | gungho_model.cpp |

### &vapour_relax

| option | type | port | note | read in |
|---|---|---|---|---|
| coordinate | enumeration | used | refuses pressure | gungho_model.cpp |
| heights | real | used |  | gungho_model.cpp |
| number_heights | integer | used |  | gungho_model.cpp |
| number_times | integer | used |  | gungho_model.cpp |
| profile_data | real | used |  | gungho_model.cpp |
| times | real | used |  | gungho_model.cpp |
| timescale | real | used |  | gungho_model.cpp |
| variable | enumeration | used |  | gungho_model.cpp |

### &vertadvect

| option | type | port | note | read in |
|---|---|---|---|---|
| heights | real | used |  | gungho_model.cpp, profile_interp.cpp |
| number_heights | integer | used |  | gungho_model.cpp, profile_interp.cpp |
| number_times | integer | used |  | gungho_model.cpp, profile_interp.cpp |
| profile_data_w | real | used |  | gungho_model.cpp, profile_interp.cpp |
| times | real | used |  | gungho_model.cpp |

### &wind_forcing

| option | type | port | note | read in |
|---|---|---|---|---|
| coordinate | enumeration | used | refuses pressure | gungho_model.cpp |
| heights | real | used |  | gungho_model.cpp |
| number_heights | integer | used |  | gungho_model.cpp |
| number_times | integer | used |  | gungho_model.cpp |
| profile_data_u | real | used |  | gungho_model.cpp |
| profile_data_v | real | used |  | gungho_model.cpp |
| times | real | used |  | gungho_model.cpp |

### &wind_relax

| option | type | port | note | read in |
|---|---|---|---|---|
| coordinate | enumeration | used | refuses pressure | gungho_model.cpp |
| heights | real | used |  | gungho_model.cpp |
| number_heights | integer | used |  | gungho_model.cpp |
| number_times | integer | used |  | gungho_model.cpp |
| times | real | used |  | gungho_model.cpp |
| timescale | real | used |  | gungho_model.cpp |
| u_profile_data | real | used |  | gungho_model.cpp |
| v_profile_data | real | used |  | gungho_model.cpp |
