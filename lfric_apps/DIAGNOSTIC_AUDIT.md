# What the port does with each diagnostic

Every diagnostic `lfric_atm` can send to XIOS, beside what the port does with it. The tables come from `tools/diagnostic_audit.py`; what the
port writes is `applications/gungho_model/diagnostic_table.inc`, which the port uses itself, so the two cannot drift apart.
**All of this is NOT BUILT, NOT TESTED** (syntax-checked only), except the diagnostics listed under "Compared with the Fortran".

| port | ids | asked for by a suite file |
|---|---|---|
| written | 435 | 222 |
| from XML | 61 | 31 |
| refused | 635 | 171 |

- **written**: the port sends it where the Fortran does. The note is the site: the Fortran's output routine.
- **from XML**: XIOS computes it (a zoom, a sum, a product) from fields the port writes.
- **refused**: a run whose output files ask for it stops at the start, with its name (`refuse_unported_diagnostics` in
  `applications/gungho_model/diagnostic_requests.cpp`). Before 2026-12-22 the file was written without values for it, in silence.

The refusal looks at the files of `diag_active_files`, and at any other enabled file whose first output falls within the run. It follows the
files the XML includes and the expressions of the field definitions. It is conditional for the sites whose ids another scheme also sends:
`conv_gr` (refused with CoMorph and Lambert-Lewis), `mphys_rain` (CoMorph), `bl_exp` (HoC), `glomap_prime_mesh` (`coarse_rad_aerosol`)
and `derived` (idealised physics alone). To run a suite configuration as it is, take the refused fields out of its files or set `write_diag=.false.`.

## Compared with the Fortran

By existing tests: `rho`, `theta`, `exner`, the winds and `divergence` (dry dynamics), `aerosol__murk`, the COSP and `bl_extra` diagnostics,
`surface__lake_evap` and `soil__soilm_change_lakes`. No Fortran output exists yet for the others. The `-aero-out` cases are prepared for the aerosol,
and `-fields-out` for the plain fields.

## Asked for by the suite and refused

The groups by what each needs:

- **averages over the tiles** (`weighted_ave_kernel`): `surface__grid_*`, `land_mean_*`, `ssi_mean_*`, `sea_ice_tile` and what the XML makes of it, `snow__grid_snowmelt`. The fields under them are held
- **optional outputs of a ported kernel**, which the port calls without them: most of `convection__`, `radiation__`, `surface__rh1p5m*`,
  `microphysics__refl_*`, `turbulence__zht`, `oblen`, `orographic_drag__`
- **the wind stresses and neutral winds** on cell centres (`turbulence__taux`, `surface__u10m_neut`, ...): held on faces only
- **diagnostic algorithms that are not ported**: cloud amounts (`cld_diags_kernel`), pressure levels, column totals, relative humidity, mean sea level pressure, tropopause, freezing level, aviation, zenith delay, height levels, potential vorticity
- **UKCA's own**: `photol_rate_*`, `o3_column_du`, `rxnflux_oh_ch4_trop`

| id | note | sent by | suite files |
|---|---|---|---|
| w_in_w3 |  | gungho_diagnostics_driver_mod.F90 | name |
| chemistry__photol_rate_jo1d |  | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__photol_rate_jno2 |  | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__photol_rate_jo3p |  | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__rxnflux_oh_ch4_trop |  | ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__o3_column_du |  | ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| cloud__cloud_amount_rnd |  | cld_diags_mod.x90 | gal_nwp, oper_nwp_gl |
| cloud__cloud_amount_maxrnd |  | cld_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, idealised, idealised1, ls_and_jedi, ral, ral_ls_and_jedi, var_ops, ver |
| cloud__ceilometer_cloud_amount_maxrnd |  | cld_diags_mod.x90 | oper_nwp_gl, ral, ver |
| cloud__cloud_base_2p5_okta |  | cld_diags_mod.x90 | idealised, idealised1, ls_and_jedi, ral, ver |
| cloud__cloud_base_4p5_okta |  | cld_diags_mod.x90 | oper_nwp_gl |
| cloud__very_low_type_cloud_amount |  | cld_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, oper_nwp_gl, ral |
| cloud__low_type_cloud_amount |  | cld_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, ls_and_jedi, name, oper_nwp_gl, ral, ral_ls_and_jedi, var_ops, ver |
| cloud__medium_type_cloud_amount |  | cld_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, ls_and_jedi, name, oper_nwp_gl, ral, ral_ls_and_jedi, var_ops, ver |
| cloud__high_type_cloud_amount |  | cld_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, name, oper_nwp_gl, ral, ver |
| cloud__very_high_type_cloud_amount |  | cld_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp |
| cloud__combined_cloud_amount |  | cld_diags_mod.x90 | idealised, idealised1, ral |
| cloud__low_cloud_base_altitude |  | cld_diags_mod.x90 | ls_and_jedi, ral_ls_and_jedi, var_ops |
| cloud__cloud_fraction_below_1000feet_asl |  | cld_diags_mod.x90 | oper_nwp_gl |
| convection__dth_conv_noshal |  | conv_diags_mod.x90 | ls_and_jedi, var_ops |
| convection__dmv_conv_noshal |  | conv_diags_mod.x90 | ls_and_jedi, var_ops |
| convection__lowest_cca_2d |  | comorph_diags_mod.x90, conv_diags_mod.x90 | oper_nwp_gl |
| convection__massflux_up_half |  | comorph_diags_mod.x90, conv_diags_mod.x90 | var_ops |
| convection__massflux_up_cmpta |  | conv_diags_mod.x90 | ls_and_jedi |
| convection__deep_prec |  | conv_diags_mod.x90 | gal_clim, gal_clim_chem |
| convection__shallow_prec |  | conv_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp |
| convection__shallow_in_col |  | conv_diags_mod.x90 | gal_nwp |
| convection__mid_prec |  | conv_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp |
| convection__mid_in_col |  | conv_diags_mod.x90 | gal_nwp |
| convection__mid_cfl_limited |  | conv_diags_mod.x90 | gal_nwp |
| convection__pres_lowest_cv_base |  | comorph_diags_mod.x90, conv_diags_mod.x90 | oper_nwp_gl |
| convection__pres_lowest_cv_top |  | comorph_diags_mod.x90, conv_diags_mod.x90 | oper_nwp_gl |
| convection__pres_cv_base |  | comorph_diags_mod.x90, conv_diags_mod.x90 | gal_nwp, name |
| convection__pres_cv_top |  | comorph_diags_mod.x90, conv_diags_mod.x90 | gal_nwp, name |
| convection__conv_cloud_base_icao_height |  | comorph_diags_mod.x90, conv_diags_mod.x90 | oper_nwp_gl |
| convection__conv_cloud_top_icao_height |  | comorph_diags_mod.x90, conv_diags_mod.x90 | oper_nwp_gl |
| convection__lowest_conv_cloud_base_icao_height |  | comorph_diags_mod.x90, conv_diags_mod.x90 | oper_nwp_gl |
| convection__lowest_conv_cloud_top_icao_height |  | comorph_diags_mod.x90, conv_diags_mod.x90 | oper_nwp_gl |
| microphysics__refl_1km |  | casim_diagnostics_mod.x90, mphys_diagnostics_mod.x90 | ral |
| microphysics__refl_comp | XML, of microphysics__refl_tot; not written: microphysics__refl_tot | the XML | ral |
| orographic_drag__dudt_orographic_drag | XML, of orographic_drag__du_orographic_drag; not written: orographic_drag__du_orographic_drag | the XML | gal_nwp |
| orographic_drag__dvdt_orographic_drag | XML, of orographic_drag__dv_orographic_drag; not written: orographic_drag__dv_orographic_drag | the XML | gal_nwp |
| orographic_drag__taux_orog_gwd |  | orographic_drag_diags_mod.x90 | oper_nwp_gl |
| orographic_drag__taux_orographic_drag | XML, of orographic_drag__taux_orog_blk, orographic_drag__taux_orog_gwd; not written: orographic_drag__taux_orog_blk, orographic_drag__taux_orog_gwd | the XML | gal_nwp, oper_nwp_gl |
| orographic_drag__tauy_orog_gwd |  | orographic_drag_diags_mod.x90 | oper_nwp_gl |
| orographic_drag__tauy_orographic_drag | XML, of orographic_drag__tauy_orog_blk, orographic_drag__tauy_orog_gwd; not written: orographic_drag__tauy_orog_blk, orographic_drag__tauy_orog_gwd | the XML | gal_nwp, oper_nwp_gl |
| surface__sea_ice_fraction | XML, of surface__sea_ice_tile, surface__tile_fraction; not written: surface__sea_ice_tile | the XML | gal_clim, gal_clim_chem, ls_and_jedi, oper_nwp_gl, ral_ls_and_jedi, var_ops, ver |
| surface__land_fraction | XML, of surface__sea_ice_tile, surface__tile_fraction; not written: surface__sea_ice_tile | the XML | gal_clim, gal_clim_chem, ls_and_jedi, oper_nwp_gl, ral, ral_ls_and_jedi, var_ops, ver |
| surface__u10m_neut |  | bl_imp_diags_mod.x90 | gal_clim, gal_clim_chem, oper_nwp_gl |
| surface__v10m_neut |  | bl_imp_diags_mod.x90 | gal_clim, gal_clim_chem, oper_nwp_gl |
| surface__wspd10m_neut |  | bl_imp_diags_mod.x90 | gal_clim, gal_clim_chem |
| surface__pseudotaux |  | bl_imp_diags_mod.x90 | name |
| surface__pseudotauy |  | bl_imp_diags_mod.x90 | name |
| surface__grid_surface_temperature |  | jules_imp_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, idealised, idealised1, ls_and_jedi, oper_nwp_gl, ral, ral_ls_and_jedi, var_ops, ver |
| surface__land_surface_temperature |  | jules_imp_diags_mod.x90 | oper_nwp_gl |
| surface__rh1p5m |  | jules_imp_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, ls_and_jedi, oper_nwp_gl, ral, ral_ls_and_jedi, var_ops, ver |
| surface__rh1p5m_ssi |  | jules_imp_diags_mod.x90 | oper_nwp_gl |
| surface__rh1p5m_land |  | jules_imp_diags_mod.x90 | oper_nwp_gl |
| surface__sea_mean_heat_flux | XML, of surface__tile_heat_flux, surface__sea_ice_tile, surface__tile_fraction; not written: surface__sea_ice_tile | the XML | oper_nwp_gl |
| surface__land_mean_heat_flux |  | jules_imp_diags_mod.x90 | oper_nwp_gl |
| surface__ssi_mean_heat_flux |  | jules_imp_diags_mod.x90 | oper_nwp_gl |
| surface__sea_mean_moisture_flux | XML, of surface__tile_moisture_flux, surface__sea_ice_tile, surface__tile_fraction; not written: surface__sea_ice_tile | the XML | oper_nwp_gl |
| surface__grid_latent_heat |  | jules_imp_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, idealised, idealised1, oper_nwp_gl, ral |
| surface__land_mean_latent_heat |  | jules_imp_diags_mod.x90 | oper_nwp_gl |
| surface__ssi_mean_latent_heat |  | jules_imp_diags_mod.x90 | oper_nwp_gl |
| surface__grid_canopy_water |  | jules_soil_diags_mod.x90 | gal_nwp, name, oper_nwp_gl |
| surface__grid_throughfall |  | jules_soil_diags_mod.x90 | gal_clim, gal_clim_chem |
| surface__grid_canopy_evap |  | jules_imp_diags_mod.x90 | gal_clim, gal_clim_chem |
| surface__soil_evap |  | jules_imp_diags_mod.x90 | gal_clim, gal_clim_chem |
| surface__grid_sublimation |  | jules_imp_diags_mod.x90 | gal_clim, gal_clim_chem, oper_nwp_gl |
| surface__snomlt_surf_htf |  | jules_imp_diags_mod.x90 | gal_clim, gal_clim_chem |
| surface__soil_surf_ht_flux |  | jules_imp_diags_mod.x90 | oper_nwp_gl |
| surface__sea_mean_lw_net | XML, of surface__surf_lw_down, surface__surf_lw_up, surface__sea_ice_tile, surface__tile_fraction; not written: surface__surf_lw_down, surface__surf_lw_up, surface__sea_ice_tile | the XML | oper_nwp_gl |
| surface__gross_prim_prod |  | jules_exp_diags_mod.f90 | gal_clim, gal_clim_chem |
| surface__surface_taux | XML, of turbulence__taux; not written: turbulence__taux | the XML | gal_clim, gal_clim_chem, gal_nwp, oper_nwp_gl |
| surface__surface_tauy | XML, of turbulence__tauy; not written: turbulence__tauy | the XML | gal_clim, gal_clim_chem, gal_nwp, oper_nwp_gl |
| snow__grid_snowmelt |  | jules_snow_diags_mod.x90 | gal_clim, gal_clim_chem |
| seaice__ssi_mean_topmelt_heat_flux |  | jules_seaice_diags_mod.x90 | oper_nwp_gl |
| soil__soil_moisture_content |  | jules_soil_diags_mod.x90 | gal_nwp, oper_nwp_gl, ral |
| turbulence__zht |  | bl_exp_diags_mod.f90 | gal_nwp, ral, var_ops |
| turbulence__oblen |  | bl_exp_diags_mod.f90 | ls_and_jedi, ral_ls_and_jedi, var_ops |
| radiation__sw_direct_toa |  | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, idealised, idealised1, oper_nwp_gl, ral |
| radiation__sw_up_toa |  | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, idealised, idealised1, oper_nwp_gl, ral |
| radiation__sw_up_surf |  | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, idealised, idealised1 |
| radiation__sw_net_surf |  | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, oper_nwp_gl, ral |
| radiation__lw_up_toa |  | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, idealised, idealised1, ral |
| radiation__lw_up_surf |  | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, idealised, idealised1 |
| radiation__lw_net_surf |  | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, ral |
| radiation__sw_direct_orog_incr_rts |  | radiation_diags_mod.x90 | ral |
| radiation__sw_diffuse_surf_rts |  | radiation_diags_mod.x90 | oper_nwp_gl |
| radiation__sw_down_uv_surf_rts |  | radiation_diags_mod.x90 | gal_nwp, oper_nwp_gl |
| radiation__sw_direct_uv_surf_rts |  | radiation_diags_mod.x90 | gal_nwp, oper_nwp_gl |
| radiation__sw_up_uv_surf_rts |  | radiation_diags_mod.x90 | gal_nwp, oper_nwp_gl |
| radiation__sw_down_uv_clear_surf_rts |  | radiation_diags_mod.x90 | gal_nwp, oper_nwp_gl |
| radiation__sw_direct_uv_clear_surf_rts |  | radiation_diags_mod.x90 | gal_nwp |
| radiation__sw_up_uv_clear_surf_rts |  | radiation_diags_mod.x90 | gal_nwp |
| radiation__sw_net_surf_rts |  | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, ral |
| radiation__sw_up_clear_toa_rts |  | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, oper_nwp_gl, ral |
| radiation__sw_down_clear_surf_rts |  | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp |
| radiation__sw_up_clear_surf_rts |  | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp |
| radiation__lw_net_surf_rts |  | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, oper_nwp_gl, ral |
| radiation__lw_up_clear_toa_rts |  | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, oper_nwp_gl, ral |
| radiation__lw_down_clear_surf_rts |  | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp |
| radiation__lw_up_clear_surf_rts |  | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp |
| radiation__cloud_cover_rts |  | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp |
| radiation__warm_cloud_top_re_microns_rts | XML, of radiation__warm_cloud_top_re_rts; not written: radiation__warm_cloud_top_re_rts | the XML | gal_clim, gal_clim_chem, gal_nwp |
| radiation__warm_cloud_top_weight_rts |  | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp |
| radiation__liq_cloud_frac_rts |  | radiation_diags_mod.x90 | gal_nwp |
| radiation__ice_cloud_frac_rts |  | radiation_diags_mod.x90 | gal_nwp |
| radiation__liq_cloud_mmr_rts |  | radiation_diags_mod.x90 | gal_nwp |
| radiation__ice_cloud_mmr_rts |  | radiation_diags_mod.x90 | gal_nwp |
| forcing__dtheta_force |  | external_forcing_alg_mod.X90 | idealised, idealised1 |
| forcing__dt_force | XML, of forcing__dtheta_force, exner_wth_n; not written: forcing__dtheta_force | the XML | idealised, idealised1 |
| processed__tot_col_dry_air_mass |  | diagnostic_alg_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, oper_nwp_gl, ral |
| processed__tot_col_m_v |  | diagnostic_alg_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, ral |
| processed__tot_col_m_cl |  | diagnostic_alg_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, idealised, idealised1, oper_nwp_gl, ral |
| processed__tot_col_m_r |  | diagnostic_alg_mod.x90 | gal_clim, gal_clim_chem, gal_nwp |
| processed__tot_col_m_ci |  | diagnostic_alg_mod.x90 | ral |
| processed__tot_col_m_s |  | diagnostic_alg_mod.x90 | gal_clim, gal_clim_chem, ral |
| processed__tot_col_m_cf | XML, of processed__tot_col_m_ci, processed__tot_col_m_s; not written: processed__tot_col_m_ci, processed__tot_col_m_s | diagnostic_alg_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, oper_nwp_gl |
| processed__tot_col_m_g |  | diagnostic_alg_mod.x90 | gal_clim, gal_clim_chem |
| processed__tot_col_wetplusdry_mass |  | diagnostic_alg_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, oper_nwp_gl, ral |
| processed__tot_col_encorr |  | diagnostic_alg_mod.x90 | gal_clim, gal_clim_chem |
| processed__rh_ice |  | rh_diag_alg_mod.x90 | oper_nwp_gl |
| processed__freeze_lev |  | freeze_lev_alg_mod.x90 | oper_nwp_gl |
| processed__zenith_total_delay |  | zenith_delay_alg_mod.x90 | oper_nwp_gl |
| processed__wbig |  | diagnostic_alg_mod.x90 | gal_clim, gal_clim_chem |
| processed__pmsl |  | pmsl_alg_mod.x90 | gal_clim, gal_clim_chem, ls_and_jedi, name, oper_nwp_gl, ral, ral_ls_and_jedi, var_ops, ver |
| processed__pv_on_theta_levs |  | diagnostics_calc_mod.F90, pv_surface_diags_alg_mod.x90 | oper_nwp_gl |
| processed__theta_on_pv2 |  | diagnostics_calc_mod.F90, pv_surface_diags_alg_mod.x90 | oper_nwp_gl |
| processed__u50m |  | height_lev_diags_alg_mod.x90 | oper_nwp_gl |
| processed__v50m |  | height_lev_diags_alg_mod.x90 | oper_nwp_gl |
| plev__heaviside |  | pres_lev_diags_alg_mod.x90 | gal_clim, gal_clim_chem |
| plev__temp |  | pres_lev_diags_alg_mod.x90 | oper_nwp_gl, ver |
| plev__temp_clim |  | pres_lev_diags_alg_mod.x90 | gal_clim, gal_clim_chem |
| plev__thetaw |  | pres_lev_diags_alg_mod.x90 | oper_nwp_gl |
| plev__u |  | pres_lev_diags_alg_mod.x90 | oper_nwp_gl, ver |
| plev__u_clim |  | pres_lev_diags_alg_mod.x90 | gal_clim, gal_clim_chem |
| plev__v |  | pres_lev_diags_alg_mod.x90 | oper_nwp_gl, ver |
| plev__v_clim |  | pres_lev_diags_alg_mod.x90 | gal_clim, gal_clim_chem |
| plev__w |  | pres_lev_diags_alg_mod.x90 | oper_nwp_gl, ver |
| plev__w_clim |  | pres_lev_diags_alg_mod.x90 | gal_clim, gal_clim_chem |
| plev__omega_clim |  | pres_lev_diags_alg_mod.x90 | gal_clim, gal_clim_chem |
| plev__geopot |  | pres_lev_diags_alg_mod.x90 | oper_nwp_gl, ver |
| plev__geopot_clim |  | pres_lev_diags_alg_mod.x90 | gal_clim, gal_clim_chem |
| plev__qv_clim |  | pres_lev_diags_alg_mod.x90 | gal_clim, gal_clim_chem |
| plev__rh_ice |  | rh_diag_alg_mod.x90 | oper_nwp_gl, ver |
| plev__rh_ice_clim |  | rh_diag_alg_mod.x90 | gal_clim, gal_clim_chem |
| plev__rh_water |  | rh_diag_alg_mod.x90 | oper_nwp_gl, ver |
| plev__xi3 |  | diagnostics_calc_mod.F90 | gal_clim, gal_clim_chem, ver |
| plev__uu_clim | XML, of plev__u_clim; not written: plev__u_clim | the XML | gal_clim, gal_clim_chem |
| plev__uv_clim | XML, of plev__u_clim, plev__v_clim; not written: plev__u_clim, plev__v_clim | the XML | gal_clim, gal_clim_chem |
| plev__uom_clim | XML, of plev__u_clim, plev__omega_clim; not written: plev__u_clim, plev__omega_clim | the XML | gal_clim, gal_clim_chem |
| plev__ut_clim | XML, of plev__u_clim, plev__temp_clim; not written: plev__u_clim, plev__temp_clim | the XML | gal_clim, gal_clim_chem |
| plev__vv_clim | XML, of plev__v_clim; not written: plev__v_clim | the XML | gal_clim, gal_clim_chem |
| plev__vom_clim | XML, of plev__v_clim, plev__omega_clim; not written: plev__v_clim, plev__omega_clim | the XML | gal_clim, gal_clim_chem |
| plev__vt_clim | XML, of plev__v_clim, plev__temp_clim; not written: plev__v_clim, plev__temp_clim | the XML | gal_clim, gal_clim_chem |
| plev__omom_clim | XML, of plev__omega_clim; not written: plev__omega_clim | the XML | gal_clim, gal_clim_chem |
| plev__omt_clim | XML, of plev__omega_clim, plev__temp_clim; not written: plev__omega_clim, plev__temp_clim | the XML | gal_clim, gal_clim_chem |
| plev__tt_clim | XML, of plev__temp_clim; not written: plev__temp_clim | the XML | gal_clim, gal_clim_chem |
| processed__sw_aer_optical_depth_rts | XML, of radiation__sw_aer_optical_depth_rts; not written: radiation__sw_aer_optical_depth_rts | the XML | gal_clim, gal_clim_chem, gal_nwp, oper_nwp_gl |
| processed__lw_aer_optical_depth_rts | XML, of radiation__lw_aer_optical_depth_rts; not written: radiation__lw_aer_optical_depth_rts | the XML | gal_clim, gal_clim_chem, gal_nwp |
| aviation__trop_pressure |  | tropopause_diags_alg_mod.x90 | oper_nwp_gl |
| aviation__trop_temperature |  | tropopause_diags_alg_mod.x90 | oper_nwp_gl |
| aviation__trop_height |  | tropopause_diags_alg_mod.x90 | oper_nwp_gl |
| aviation__trop_icao_height |  | tropopause_diags_alg_mod.x90 | oper_nwp_gl |
| aviation__geopot_thickness_850 |  | aviation_diags_alg_mod.x90, pres_lev_diags_alg_mod.x90 | oper_nwp_gl |
| aviation__geopot_thickness_500 |  | aviation_diags_alg_mod.x90, pres_lev_diags_alg_mod.x90 | oper_nwp_gl |
| aviation__snow_probability |  | aviation_diags_alg_mod.x90, pres_lev_diags_alg_mod.x90 | oper_nwp_gl |
| aviation__uv_wind_divergence |  | aviation_diags_alg_mod.x90 | oper_nwp_gl |
| init_area_at_msl |  | gungho_diagnostics_driver_mod.F90 | initial_diags |

## How to repeat it

    python3 tools/diagnostic_audit.py <Fortran lfric_apps>                  # the tables
    python3 tools/diagnostic_audit.py <Fortran lfric_apps> --unwritten      # those the suite asks for and the port refuses
    python3 tools/diagnostic_audit.py <Fortran lfric_apps> --cases reference  # reference cases the refusal would stop: none of 401

The senders are found by text, so "no sender" is a hint, not a proof.

## All diagnostics

### (no section)

| id | port | note | sent by | suite files |
|---|---|---|---|---|
| m_cf | from XML | of m_ci, m_s | the XML | gal_clim, gal_clim_chem, gal_nwp, idealised, idealised1, name, ral, var_ops |
| theta_in_w3 | written | derived | gungho_diagnostics_driver_mod.F90 |  |
| rho_in_wth | written | derived | gungho_diagnostics_driver_mod.F90 |  |
| wetrho_in_w3 | written | derived | gungho_diagnostics_driver_mod.F90 | idealised, idealised1 |
| wetrho_in_wth | written | derived | gungho_diagnostics_driver_mod.F90 |  |
| exner_in_wth | written | derived | gungho_diagnostics_driver_mod.F90 | ls_and_jedi, ral, ral_ls_and_jedi, var_ops |
| exner_wth_n | written | derived | gungho_diagnostics_driver_mod.F90 |  |
| u_in_w2h | written | gungho | diagnostics_io_mod.x90, gungho_diagnostics_driver_mod.F90 |  |
| v_in_w2h | written | gungho | diagnostics_io_mod.x90, gungho_diagnostics_driver_mod.F90 |  |
| w_in_wth | written | gungho | diagnostics_io_mod.x90, gungho_diagnostics_driver_mod.F90 | gal_nwp, idealised, idealised1, ls_and_jedi, oper_nwp_gl, ral_ls_and_jedi, var_ops |
| u_in_w3 | written | derived | gungho_diagnostics_driver_mod.F90 | gal_clim, gal_clim_chem, gal_nwp, idealised, idealised1, ls_and_jedi, name, oper_nwp_gl, ral, ral_ls_and_jedi, var_ops |
| v_in_w3 | written | derived | gungho_diagnostics_driver_mod.F90 | gal_nwp, idealised, idealised1, ls_and_jedi, name, oper_nwp_gl, ral, ral_ls_and_jedi, var_ops |
| w_in_w3 | refused |  | gungho_diagnostics_driver_mod.F90 | name |
| velocity_w2v | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| xi1 | refused |  | diagnostics_calc_mod.F90 |  |
| xi2 | refused |  | diagnostics_calc_mod.F90 |  |
| xi3 | refused |  | diagnostics_calc_mod.F90 |  |
| divergence | written | gungho | diagnostics_calc_mod.F90 | ral |
| potential_vorticity | refused |  | diagnostics_calc_mod.F90 |  |
| shear | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| visc_h | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| visc_m | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| theta_star | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| u_in_w3_star | refused |  | no sender |  |
| v_in_w3_star | refused |  | no sender |  |
| w_in_w3_star | refused |  | no sender |  |
| height_w3 | written | gungho | gungho_diagnostics_driver_mod.F90 | ls_and_jedi, ral_ls_and_jedi |
| height_wth | written | gungho | gungho_diagnostics_driver_mod.F90 | ls_and_jedi, ral_ls_and_jedi, var_ops |
| height_w2h | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| height_w0 | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| u_nudging_ext_ref | refused |  | no sender |  |
| v_nudging_ext_ref | refused |  | no sender |  |
| temperature_nudging_ext_ref | refused |  | no sender |  |
| surface_pressure_nudging_ext_ref | refused |  | no sender |  |
| theta_nudging_ref | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| u_in_w3_nudging_ref | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| v_in_w3_nudging_ref | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| orography | from XML | of height_wth | the XML | gal_clim, gal_clim_chem, ls_and_jedi, name, oper_nwp_gl, ral_ls_and_jedi, var_ops, ver |
| accumulated_fluxes | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| aam_in_w3 | refused |  | conservation_algorithm_mod.x90 |  |
| ke_uv_in_w3 | refused |  | conservation_algorithm_mod.x90 |  |
| ke_w_in_w3 | refused |  | conservation_algorithm_mod.x90 |  |
| init_theta | written | gungho | gungho_diagnostics_driver_mod.F90 | initial_diags |
| init_m_v | written | gungho | gungho_diagnostics_driver_mod.F90 | initial_diags |
| init_m_cl | written | gungho | gungho_diagnostics_driver_mod.F90 | initial_diags |
| init_m_r | written | gungho | gungho_diagnostics_driver_mod.F90 | initial_diags |
| init_m_ci | written | gungho | gungho_diagnostics_driver_mod.F90 |  |
| init_m_s | written | gungho | gungho_diagnostics_driver_mod.F90 | initial_diags |
| init_m_g | written | gungho | gungho_diagnostics_driver_mod.F90 |  |
| init_rho | written | gungho | gungho_diagnostics_driver_mod.F90 | initial_diags |
| init_xi1 | refused |  | diagnostics_calc_mod.F90 |  |
| init_xi2 | refused |  | diagnostics_calc_mod.F90 |  |
| init_xi3 | refused |  | diagnostics_calc_mod.F90 |  |
| init_u_in_w2h | written | gungho | diagnostics_io_mod.x90, gungho_diagnostics_driver_mod.F90 | initial_diags |
| init_v_in_w2h | written | gungho | diagnostics_io_mod.x90, gungho_diagnostics_driver_mod.F90 | initial_diags |
| init_w_in_wth | written | gungho | diagnostics_io_mod.x90, gungho_diagnostics_driver_mod.F90 | initial_diags |
| init_potential_vorticity | refused |  | diagnostics_calc_mod.F90 |  |
| init_divergence | written | gungho | diagnostics_calc_mod.F90 |  |
| init_exner | written | gungho | gungho_diagnostics_driver_mod.F90 | initial_diags |
| init_height_w3 | written | gungho | gungho_diagnostics_driver_mod.F90 | initial_diags |
| init_height_wth | written | gungho | gungho_diagnostics_driver_mod.F90 | initial_diags |
| init_height_w0 | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| init_height_w2h | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| init_ageofair | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| init_area_at_msl | refused |  | gungho_diagnostics_driver_mod.F90 | initial_diags |
| lbc_u1 | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| lbc_u2 | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| lbc_u3 | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| lbc_theta | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| lbc_m_v | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| lbc_q | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| lbc_rho | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| lbc_rho_r2 | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| lbc_exner | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| readlbc_h_u | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| readlbc_v_u | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| readlbc_h_u1 | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| readlbc_h_u2 | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| readlbc_h_u3 | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| init_lbc_u1 | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| init_lbc_u2 | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| init_lbc_u3 | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| init_lbc_theta | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| init_lbc_m_v | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| init_lbc_q | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| init_lbc_rho | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| init_lbc_rho_r2 | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| init_lbc_exner | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| init_readlbc_h_u | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| init_readlbc_v_u | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| init_readlbc_h_u1 | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| init_readlbc_h_u2 | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| init_readlbc_h_u3 | refused |  | gungho_diagnostics_driver_mod.F90 |  |
| w3_mask | refused |  | no sender |  |
| wtheta_mask | refused |  | no sender |  |
| w3lbc_mask | refused |  | limited_area_constants_mod.x90 |  |
| wthetalbc_mask | refused |  | limited_area_constants_mod.x90 |  |
| w3blend_mask | refused |  | no sender |  |
| wthetablend_mask | refused |  | no sender |  |
| onion_layers | refused |  | no sender |  |
| h_w2_mask | refused |  | no sender |  |
| h_w2lbc_mask | refused |  | no sender |  |
| h_w2boundary_mask | refused |  | no sender |  |
| h_w2blend_mask | refused |  | no sender |  |
| v_w2_mask | refused |  | no sender |  |
| v_w2lbc_mask | refused |  | no sender |  |
| v_w2blend_mask | refused |  | no sender |  |
| v_w2boundary_mask | refused |  | no sender |  |
| theta | written | gungho | gungho_diagnostics_driver_mod.F90 | gal_clim, gal_clim_chem, gal_nwp, idealised, idealised1, ls_and_jedi, oper_nwp_gl, ral, ral_ls_and_jedi, var_ops |
| rho | written | gungho | gungho_diagnostics_driver_mod.F90 | gal_nwp, idealised, idealised1, ls_and_jedi, ral_ls_and_jedi |
| exner | written | gungho | gungho_diagnostics_driver_mod.F90 | ls_and_jedi, oper_nwp_gl, ral_ls_and_jedi, var_ops |
| m_v | written | gungho | gungho_diagnostics_driver_mod.F90 | gal_clim, gal_clim_chem, gal_nwp, idealised, idealised1, ls_and_jedi, ral, ral_ls_and_jedi, var_ops |
| m_cl | written | gungho | gungho_diagnostics_driver_mod.F90 | gal_clim, gal_clim_chem, gal_nwp, idealised, idealised1, ls_and_jedi, name, ral, ral_ls_and_jedi, var_ops |
| m_r | written | gungho | gungho_diagnostics_driver_mod.F90 | gal_clim, gal_clim_chem, gal_nwp, idealised, idealised1, ls_and_jedi, ral, ral_ls_and_jedi, var_ops |
| m_ci | written | gungho | gungho_diagnostics_driver_mod.F90 | ral_ls_and_jedi |
| m_s | written | gungho | gungho_diagnostics_driver_mod.F90 | ls_and_jedi |
| m_g | written | gungho | gungho_diagnostics_driver_mod.F90 |  |

### advection

| id | port | note | sent by | suite files |
|---|---|---|---|---|
| advection__dtheta_adv | refused |  | si_diagnostics_mod.x90 |  |
| advection__dt_adv | refused | XML, of advection__dtheta_adv, exner_wth_n; not written: advection__dtheta_adv | the XML |  |
| advection__du_adv | refused |  | si_diagnostics_mod.x90 |  |
| advection__dv_adv | refused |  | si_diagnostics_mod.x90 |  |
| advection__dw_adv | refused |  | si_diagnostics_mod.x90 |  |
| advection__dmv_adv | refused |  | si_diagnostics_mod.x90 |  |
| advection__dmcl_adv | refused |  | si_diagnostics_mod.x90 |  |
| advection__dms_adv | refused |  | si_diagnostics_mod.x90 |  |
| advection__dmci_adv | refused |  | si_diagnostics_mod.x90 |  |
| advection__dbcf_adv | refused |  | cld_incs_mod.x90 |  |
| advection__dcfl_adv | refused |  | cld_incs_mod.x90 |  |
| advection__dcff_adv | refused |  | cld_incs_mod.x90 |  |

### aerosol

| id | port | note | sent by | suite files |
|---|---|---|---|---|
| aerosol__murk | written | bl_extra | bl_extra_diags_mod.x90 |  |
| aerosol__dust_flux | written | jules_exp | jules_exp_diags_mod.f90 |  |
| aerosol__n_nuc_sol | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 | gal_clim_chem |
| aerosol__nuc_sol_su | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 | gal_clim_chem |
| aerosol__nuc_sol_om | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 |  |
| aerosol__n_ait_sol | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 | gal_clim_chem |
| aerosol__ait_sol_su | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 | gal_clim_chem |
| aerosol__ait_sol_bc | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 | gal_clim_chem |
| aerosol__ait_sol_om | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 | gal_clim_chem |
| aerosol__n_acc_sol | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 | gal_clim_chem |
| aerosol__acc_sol_su | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 | gal_clim_chem |
| aerosol__acc_sol_bc | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 | gal_clim_chem |
| aerosol__acc_sol_om | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 | gal_clim_chem |
| aerosol__acc_sol_ss | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 | gal_clim_chem |
| aerosol__n_cor_sol | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 | gal_clim_chem |
| aerosol__cor_sol_su | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 |  |
| aerosol__cor_sol_bc | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 |  |
| aerosol__cor_sol_om | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 |  |
| aerosol__cor_sol_ss | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 | gal_clim_chem |
| aerosol__n_ait_ins | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 | gal_clim_chem |
| aerosol__ait_ins_bc | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 | gal_clim_chem |
| aerosol__ait_ins_om | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 | gal_clim_chem |
| aerosol__n_acc_ins | written | glomap | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 | gal_clim_chem, ls_and_jedi |
| aerosol__acc_ins_du | written | glomap | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 | gal_clim_chem, ls_and_jedi |
| aerosol__n_cor_ins | written | glomap | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 | gal_clim_chem, ls_and_jedi |
| aerosol__cor_ins_du | written | glomap | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 | gal_clim_chem, ls_and_jedi |
| aerosol__mconc_du_acc_ins | written | glomap_prime_mesh | glomap_ccn_diags_mod.x90 | gal_clim_chem |
| aerosol__mconc_du_cor_ins | written | glomap_prime_mesh | glomap_ccn_diags_mod.x90 | gal_clim_chem |
| aerosol__ccn_number_conc_3nm | written | glomap_prime_mesh | glomap_ccn_diags_mod.x90 | gal_clim_chem |
| aerosol__ccn_number_conc_30nm | written | glomap_prime_mesh | glomap_ccn_diags_mod.x90 | gal_clim_chem |
| aerosol__ccn_number_conc_50nm | written | glomap_prime_mesh | glomap_ccn_diags_mod.x90 | gal_clim_chem |
| aerosol__cloud_drop_no_conc | written | glomap | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 | gal_clim_chem, ls_and_jedi, ral |
| aerosol__drydp_ait_sol | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 |  |
| aerosol__drydp_acc_sol | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 |  |
| aerosol__drydp_cor_sol | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 |  |
| aerosol__drydp_ait_ins | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 |  |
| aerosol__drydp_acc_ins | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 |  |
| aerosol__drydp_cor_ins | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 |  |
| aerosol__wetdp_ait_sol | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 |  |
| aerosol__wetdp_acc_sol | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 |  |
| aerosol__wetdp_cor_sol | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 |  |
| aerosol__rhopar_ait_sol | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 |  |
| aerosol__rhopar_acc_sol | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 |  |
| aerosol__rhopar_cor_sol | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 |  |
| aerosol__rhopar_ait_ins | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 |  |
| aerosol__rhopar_acc_ins | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 |  |
| aerosol__rhopar_cor_ins | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 |  |
| aerosol__pvol_wat_ait_sol | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 |  |
| aerosol__pvol_wat_acc_sol | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 |  |
| aerosol__pvol_wat_cor_sol | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 |  |
| aerosol__pvol_su_ait_sol | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 |  |
| aerosol__pvol_bc_ait_sol | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 |  |
| aerosol__pvol_om_ait_sol | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90, glomap_aerosol_alg_mod.x90 |  |
| aerosol__pvol_su_acc_sol | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90 |  |
| aerosol__pvol_bc_acc_sol | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90 |  |
| aerosol__pvol_om_acc_sol | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90 |  |
| aerosol__pvol_ss_acc_sol | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90 |  |
| aerosol__pvol_su_cor_sol | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90 |  |
| aerosol__pvol_bc_cor_sol | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90 |  |
| aerosol__pvol_om_cor_sol | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90 |  |
| aerosol__pvol_ss_cor_sol | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90 |  |
| aerosol__pvol_bc_ait_ins | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90 |  |
| aerosol__pvol_om_ait_ins | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90 |  |
| aerosol__pvol_du_acc_ins | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90 |  |
| aerosol__pvol_du_cor_ins | written | glomap_prime_mesh | aerosol_ukca_alg_mod.x90 |  |
| aerosol__aod_ukca_ait_sol | written | radaer | radaer_diags_mod.x90 | gal_clim, gal_nwp |
| aerosol__aaod_ukca_ait_sol | written | radaer | radaer_diags_mod.x90 | gal_clim, gal_nwp |
| aerosol__aod_ukca_acc_sol | written | radaer | radaer_diags_mod.x90 | gal_clim, gal_nwp |
| aerosol__aaod_ukca_acc_sol | written | radaer | radaer_diags_mod.x90 | gal_clim, gal_nwp |
| aerosol__aod_ukca_cor_sol | written | radaer | radaer_diags_mod.x90 | gal_clim, gal_nwp |
| aerosol__aaod_ukca_cor_sol | written | radaer | radaer_diags_mod.x90 | gal_clim, gal_nwp |
| aerosol__aod_ukca_ait_ins | written | radaer | radaer_diags_mod.x90 | gal_clim, gal_nwp |
| aerosol__aaod_ukca_ait_ins | written | radaer | radaer_diags_mod.x90 | gal_clim, gal_nwp |
| aerosol__aod_ukca_acc_ins | written | radaer | radaer_diags_mod.x90 | gal_clim, gal_nwp |
| aerosol__aaod_ukca_acc_ins | written | radaer | radaer_diags_mod.x90 | gal_clim, gal_nwp |
| aerosol__aod_ukca_cor_ins | written | radaer | radaer_diags_mod.x90 | gal_clim, gal_nwp |
| aerosol__aaod_ukca_cor_ins | written | radaer | radaer_diags_mod.x90 | gal_clim, gal_nwp |
| aerosol__easy_sw_abs | refused |  | easyaerosol_diags_mod.X90 |  |
| aerosol__easy_sw_sca | refused |  | easyaerosol_diags_mod.X90 |  |
| aerosol__easy_sw_ext | refused |  | easyaerosol_diags_mod.X90 |  |
| aerosol__easy_sw_asy | refused |  | easyaerosol_diags_mod.X90 |  |
| aerosol__easy_lw_abs | refused |  | easyaerosol_diags_mod.X90 |  |
| aerosol__easy_lw_sca | refused |  | easyaerosol_diags_mod.X90 |  |
| aerosol__easy_lw_ext | refused |  | easyaerosol_diags_mod.X90 |  |
| aerosol__easy_lw_asy | refused |  | easyaerosol_diags_mod.X90 |  |
| aerosol__aer_sw_abs_per_m | refused |  | easyaerosol_diags_mod.X90 |  |
| aerosol__aer_sw_sca_per_m | refused |  | easyaerosol_diags_mod.X90 |  |
| aerosol__aer_lw_abs_per_m | refused |  | easyaerosol_diags_mod.X90 |  |
| aerosol__aer_lw_sca_per_m | refused |  | easyaerosol_diags_mod.X90 |  |

### aviation

| id | port | note | sent by | suite files |
|---|---|---|---|---|
| aviation__trop_pressure | refused |  | tropopause_diags_alg_mod.x90 | oper_nwp_gl |
| aviation__trop_temperature | refused |  | tropopause_diags_alg_mod.x90 | oper_nwp_gl |
| aviation__trop_height | refused |  | tropopause_diags_alg_mod.x90 | oper_nwp_gl |
| aviation__trop_icao_height | refused |  | tropopause_diags_alg_mod.x90 | oper_nwp_gl |
| aviation__geopot_thickness_850 | refused |  | aviation_diags_alg_mod.x90, pres_lev_diags_alg_mod.x90 | oper_nwp_gl |
| aviation__geopot_thickness_500 | refused |  | aviation_diags_alg_mod.x90, pres_lev_diags_alg_mod.x90 | oper_nwp_gl |
| aviation__snow_probability | refused |  | aviation_diags_alg_mod.x90, pres_lev_diags_alg_mod.x90 | oper_nwp_gl |
| aviation__uv_wind_divergence | refused |  | aviation_diags_alg_mod.x90 | oper_nwp_gl |

### casim

| id | port | note | sent by | suite files |
|---|---|---|---|---|
| casim__nl_mphys | written | casim | casim_diagnostics_mod.x90 |  |
| casim__nr_mphys | written | casim | casim_diagnostics_mod.x90 |  |
| casim__ni_mphys | written | casim | casim_diagnostics_mod.x90 |  |
| casim__ns_mphys | written | casim | casim_diagnostics_mod.x90 |  |
| casim__ng_mphys | written | casim | casim_diagnostics_mod.x90 |  |
| casim__nl_mphys_act | refused |  | casim_activate_alg_mod.x90 |  |
| casim__ni_mphys_act | refused |  | casim_activate_alg_mod.x90 |  |

### chemistry

| id | port | note | sent by | suite files |
|---|---|---|---|---|
| chemistry__emiss_c2h6 | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__emiss_c3h8 | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__emiss_c5h8 | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__emiss_ch4 | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__emiss_co | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__emiss_hcho | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__emiss_me2co | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__emiss_mecho | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__emiss_nh3 | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__emiss_no | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__emiss_meoh | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__emiss_no_aircrft | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__o3p | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__o1d | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__o3 | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__n | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__no | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__no3 | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__lumped_n | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__no2 | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__n2o5 | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__ho2no2 | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__hono2 | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__h2o2 | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__ch4 | written | ukca_chemistry, flexchem | aerosol_ukca_alg_mod.x90, flexchem_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | flexchem, gal_clim_chem |
| chemistry__co | written | ukca_chemistry, flexchem | aerosol_ukca_alg_mod.x90, flexchem_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | flexchem, gal_clim_chem |
| chemistry__hcho | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__meoo | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__meooh | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__h | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__oh | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__ho2 | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__cl | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__cl2o2 | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__clo | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__oclo | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__br | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__lumped_br | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__bro | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__brcl | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__brono2 | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__n2o | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__lumped_cl | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__hcl | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__hocl | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__hbr | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__hobr | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__clono2 | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__cfcl3 | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__cf2cl2 | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__mebr | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__hono | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__c2h6 | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__etoo | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__etooh | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__mecho | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__meco3 | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__pan | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__c3h8 | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__n_proo | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__i_proo | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__n_prooh | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__i_prooh | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__etcho | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__etco3 | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__me2co | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__mecoch2oo | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__mecoch2ooh | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__ppan | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__meono2 | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__c5h8 | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__iso2 | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__isooh | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__ison | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__macr | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__macro2 | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__macrooh | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__mpan | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__hacet | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__mgly | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__nald | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__hcooh | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__meco3h | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__meco2h | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__h2 | written | ukca_chemistry, flexchem | aerosol_ukca_alg_mod.x90, flexchem_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | flexchem, gal_clim_chem |
| chemistry__meoh | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__msa | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__nh3 | written | ukca_chemistry, flexchem | aerosol_ukca_alg_mod.x90, flexchem_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | flexchem, gal_clim_chem |
| chemistry__cs2 | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__csul | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__h2s | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__so3 | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__passive_o3 | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__age_of_air | written | ukca_chemistry | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__dms | written | ukca | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__so2 | written | ukca | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__h2so4 | written | ukca | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__dmso | written | ukca | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__monoterpene | written | ukca | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__secondary_organic | written | ukca | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__co2 | refused |  | ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__h2o | written | flexchem | flexchem_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | flexchem |
| chemistry__hcn | refused |  | ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__he | written | flexchem | flexchem_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | flexchem |
| chemistry__n2 | refused |  | ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__o2 | refused |  | ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 |  |
| chemistry__cs | written | flexchem | flexchem_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | flexchem |
| chemistry__k | written | flexchem | flexchem_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | flexchem |
| chemistry__li | written | flexchem | flexchem_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | flexchem |
| chemistry__na | written | flexchem | flexchem_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | flexchem |
| chemistry__rb | written | flexchem | flexchem_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | flexchem |
| chemistry__tio | written | flexchem | flexchem_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | flexchem |
| chemistry__vo | written | flexchem | flexchem_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | flexchem |
| chemistry__photol_rate_jo1d | refused |  | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__photol_rate_jno2 | refused |  | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__photol_rate_jo3p | refused |  | aerosol_ukca_alg_mod.x90, ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__rxnflux_oh_ch4_trop | refused |  | ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |
| chemistry__o3_column_du | refused |  | ukca_diag_setup_mod.f90, ukca_diags_interface_mod.x90 | gal_clim_chem |

### cloud

| id | port | note | sent by | suite files |
|---|---|---|---|---|
| cloud__area_fraction | written | cloud | cld_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, idealised, idealised1, oper_nwp_gl |
| cloud__bulk_fraction | written | cloud | cld_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, idealised, idealised1, ls_and_jedi, oper_nwp_gl, ral_ls_and_jedi, var_ops |
| cloud__liquid_fraction | written | cloud | cld_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, ls_and_jedi, oper_nwp_gl, ral_ls_and_jedi, var_ops |
| cloud__frozen_fraction | written | cloud | cld_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, ls_and_jedi, oper_nwp_gl, ral_ls_and_jedi, var_ops |
| cloud__cf_liq_n | refused |  | cld_diags_mod.x90 |  |
| cloud__cf_fro_n | refused |  | cld_diags_mod.x90 |  |
| cloud__cf_bulk_n | refused |  | cld_diags_mod.x90 |  |
| cloud__rh_crit | written | cloud | cld_diags_mod.x90 |  |
| cloud__departure_exner_wth | refused |  | cld_diags_mod.x90 |  |
| cloud__tau_dec_bm | refused |  | cld_diags_mod.x90 |  |
| cloud__tau_hom_bm | refused |  | cld_diags_mod.x90 |  |
| cloud__tau_mph_bm | refused |  | cld_diags_mod.x90 |  |
| cloud__sskew_bm | refused |  | cld_diags_mod.x90 |  |
| cloud__svar_bm | refused |  | cld_diags_mod.x90 |  |
| cloud__svar_tb | refused |  | cld_diags_mod.x90 |  |
| cloud__sigma_ml | refused |  | cld_diags_mod.x90 |  |
| cloud__sigma_mi | refused |  | cld_diags_mod.x90 |  |
| cloud__dtheta_pc2_rad | refused |  | cld_diags_mod.x90, pc2_rad_response_alg_mod.x90 |  |
| cloud__dt_pc2_rad | refused | XML, of cloud__dtheta_pc2_rad, exner_wth_n; not written: cloud__dtheta_pc2_rad | cld_diags_mod.x90 |  |
| cloud__dtheta_pc2_checks | refused |  | cld_diags_mod.x90, pc2_checks_alg_mod.x90 |  |
| cloud__dt_pc2_checks | refused | XML, of cloud__dtheta_pc2_checks, exner_wth_n; not written: cloud__dtheta_pc2_checks | cld_diags_mod.x90 |  |
| cloud__dtheta_pc2_pressure_change | refused |  | cld_diags_mod.x90, pc2_pressure_forcing_alg_mod.x90 |  |
| cloud__dt_pc2_pressure_change | refused | XML, of cloud__dtheta_pc2_pressure_change, exner_in_wth; not written: cloud__dtheta_pc2_pressure_change | cld_diags_mod.x90 |  |
| cloud__dtheta_pc2_pressure_change_b4_conv | refused |  | cld_diags_mod.x90, pc2_pressure_forcing_alg_mod.x90 |  |
| cloud__dt_pc2_pressure_change_b4_conv | refused | XML, of cloud__dtheta_pc2_pressure_change_b4_conv, exner_wth_n; not written: cloud__dtheta_pc2_pressure_change_b4_conv | cld_diags_mod.x90 |  |
| cloud__dtheta_pc2_conv_coupling | refused | XML, of cloud__dt_pc2_conv_coupling, exner_wth_n; not written: cloud__dt_pc2_conv_coupling | cld_diags_mod.x90 |  |
| cloud__dt_pc2_conv_coupling | refused |  | cld_diags_mod.x90, pc2_conv_coupling_alg_mod.x90 |  |
| cloud__dtheta_pc2_initiation | refused |  | cld_diags_mod.x90, pc2_initiation_alg_mod.x90 |  |
| cloud__dt_pc2_initiation | refused | XML, of cloud__dtheta_pc2_initiation, exner_in_wth; not written: cloud__dtheta_pc2_initiation | cld_diags_mod.x90 |  |
| cloud__dtheta_pc2_initiation_b4_conv | refused |  | cld_diags_mod.x90, pc2_initiation_alg_mod.x90 |  |
| cloud__dt_pc2_initiation_b4_conv | refused | XML, of cloud__dtheta_pc2_initiation_b4_conv, exner_wth_n; not written: cloud__dtheta_pc2_initiation_b4_conv | cld_diags_mod.x90 |  |
| cloud__dmv_pc2_rad | refused |  | cld_diags_mod.x90, pc2_rad_response_alg_mod.x90 |  |
| cloud__dmv_pc2_checks | refused |  | cld_diags_mod.x90, pc2_checks_alg_mod.x90 |  |
| cloud__dmv_pc2_pressure_change | refused |  | cld_diags_mod.x90, pc2_pressure_forcing_alg_mod.x90 |  |
| cloud__dmv_pc2_pressure_change_b4_conv | refused |  | cld_diags_mod.x90, pc2_pressure_forcing_alg_mod.x90 |  |
| cloud__dmv_pc2_conv_coupling | refused |  | cld_diags_mod.x90, pc2_conv_coupling_alg_mod.x90 |  |
| cloud__dmv_pc2_initiation | refused |  | cld_diags_mod.x90, pc2_initiation_alg_mod.x90 |  |
| cloud__dmv_pc2_initiation_b4_conv | refused |  | cld_diags_mod.x90, pc2_initiation_alg_mod.x90 |  |
| cloud__dmcl_pc2_rad | refused |  | cld_diags_mod.x90, pc2_rad_response_alg_mod.x90 |  |
| cloud__dmcl_pc2_checks | refused |  | cld_diags_mod.x90, pc2_checks_alg_mod.x90 |  |
| cloud__dmcl_pc2_pressure_change | refused |  | cld_diags_mod.x90, pc2_pressure_forcing_alg_mod.x90 |  |
| cloud__dmcl_pc2_pressure_change_b4_conv | refused |  | cld_diags_mod.x90, pc2_pressure_forcing_alg_mod.x90 |  |
| cloud__dmcl_pc2_conv_coupling | refused |  | cld_diags_mod.x90, pc2_conv_coupling_alg_mod.x90 |  |
| cloud__dmcl_pc2_initiation | refused |  | cld_diags_mod.x90, pc2_initiation_alg_mod.x90 |  |
| cloud__dmcl_pc2_initiation_b4_conv | refused |  | cld_diags_mod.x90, pc2_initiation_alg_mod.x90 |  |
| cloud__dmci_pc2_checks | refused |  | cld_diags_mod.x90, pc2_checks_alg_mod.x90 |  |
| cloud__dms_pc2_checks | refused |  | cld_diags_mod.x90, pc2_checks_alg_mod.x90 |  |
| cloud__dms_pc2_conv_coupling | refused |  | cld_diags_mod.x90, pc2_conv_coupling_alg_mod.x90 |  |
| cloud__dmci_pc2_initiation | refused |  | cld_diags_mod.x90, pc2_initiation_alg_mod.x90 |  |
| cloud__dms_pc2_initiation | refused |  | cld_diags_mod.x90, pc2_initiation_alg_mod.x90 |  |
| cloud__dmci_pc2_initiation_b4_conv | refused |  | cld_diags_mod.x90, pc2_initiation_alg_mod.x90 |  |
| cloud__dms_pc2_initiation_b4_conv | refused |  | cld_diags_mod.x90, pc2_initiation_alg_mod.x90 |  |
| cloud__dbcf_pc2_rad | refused |  | cld_diags_mod.x90, cld_incs_mod.x90, pc2_rad_response_alg_mod.x90 |  |
| cloud__dbcf_pc2_checks | refused |  | cld_diags_mod.x90, cld_incs_mod.x90, pc2_checks_alg_mod.x90 |  |
| cloud__dbcf_pc2_pressure_change | refused |  | cld_diags_mod.x90, cld_incs_mod.x90, pc2_pressure_forcing_alg_mod.x90 |  |
| cloud__dbcf_pc2_pressure_change_b4_conv | refused |  | cld_diags_mod.x90, cld_incs_mod.x90, pc2_pressure_forcing_alg_mod.x90 |  |
| cloud__dbcf_pc2_conv_coupling | refused |  | cld_diags_mod.x90, cld_incs_mod.x90, pc2_conv_coupling_alg_mod.x90 |  |
| cloud__dbcf_pc2_initiation | refused |  | cld_diags_mod.x90, cld_incs_mod.x90, pc2_initiation_alg_mod.x90 |  |
| cloud__dbcf_pc2_initiation_b4_conv | refused |  | cld_diags_mod.x90, cld_incs_mod.x90, pc2_initiation_alg_mod.x90 |  |
| cloud__dcfl_pc2_rad | refused |  | cld_diags_mod.x90, cld_incs_mod.x90, pc2_rad_response_alg_mod.x90 |  |
| cloud__dcfl_pc2_checks | refused |  | cld_diags_mod.x90, cld_incs_mod.x90, pc2_checks_alg_mod.x90 |  |
| cloud__dcfl_pc2_pressure_change | refused |  | cld_diags_mod.x90, cld_incs_mod.x90, pc2_pressure_forcing_alg_mod.x90 |  |
| cloud__dcfl_pc2_pressure_change_b4_conv | refused |  | cld_diags_mod.x90, cld_incs_mod.x90, pc2_pressure_forcing_alg_mod.x90 |  |
| cloud__dcfl_pc2_conv_coupling | refused |  | cld_diags_mod.x90, cld_incs_mod.x90, pc2_conv_coupling_alg_mod.x90 |  |
| cloud__dcfl_pc2_initiation | refused |  | cld_diags_mod.x90, cld_incs_mod.x90, pc2_initiation_alg_mod.x90 |  |
| cloud__dcfl_pc2_initiation_b4_conv | refused |  | cld_diags_mod.x90, cld_incs_mod.x90, pc2_initiation_alg_mod.x90 |  |
| cloud__dcff_pc2_checks | refused |  | cld_diags_mod.x90, cld_incs_mod.x90, pc2_checks_alg_mod.x90 |  |
| cloud__dcff_pc2_conv_coupling | refused |  | cld_diags_mod.x90, cld_incs_mod.x90, pc2_conv_coupling_alg_mod.x90 |  |
| cloud__dcff_pc2_initiation | refused |  | cld_diags_mod.x90, cld_incs_mod.x90, pc2_initiation_alg_mod.x90 |  |
| cloud__dcff_pc2_initiation_b4_conv | refused |  | cld_diags_mod.x90, cld_incs_mod.x90, pc2_initiation_alg_mod.x90 |  |
| cloud__cloud_amount_max | refused |  | cld_diags_mod.x90 |  |
| cloud__cloud_amount_rnd | refused |  | cld_diags_mod.x90 | gal_nwp, oper_nwp_gl |
| cloud__cloud_amount_maxrnd | refused |  | cld_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, idealised, idealised1, ls_and_jedi, ral, ral_ls_and_jedi, var_ops, ver |
| cloud__ceilometer_cloud_amount_maxrnd | refused |  | cld_diags_mod.x90 | oper_nwp_gl, ral, ver |
| cloud__cloud_base_0p1_okta | refused |  | cld_diags_mod.x90 |  |
| cloud__cloud_base_2p5_okta | refused |  | cld_diags_mod.x90 | idealised, idealised1, ls_and_jedi, ral, ver |
| cloud__cloud_base_4p5_okta | refused |  | cld_diags_mod.x90 | oper_nwp_gl |
| cloud__cloud_base_7p9_okta | refused |  | cld_diags_mod.x90 |  |
| cloud__cloud_top_2p5_okta | refused |  | cld_diags_mod.x90 |  |
| cloud__very_low_type_cloud_amount | refused |  | cld_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, oper_nwp_gl, ral |
| cloud__low_type_cloud_amount | refused |  | cld_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, ls_and_jedi, name, oper_nwp_gl, ral, ral_ls_and_jedi, var_ops, ver |
| cloud__medium_type_cloud_amount | refused |  | cld_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, ls_and_jedi, name, oper_nwp_gl, ral, ral_ls_and_jedi, var_ops, ver |
| cloud__high_type_cloud_amount | refused |  | cld_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, name, oper_nwp_gl, ral, ver |
| cloud__very_high_type_cloud_amount | refused |  | cld_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp |
| cloud__combined_cloud_amount | refused |  | cld_diags_mod.x90 | idealised, idealised1, ral |
| cloud__icing_sfip_li_bcf | refused |  | cld_diags_mod.x90 |  |
| cloud__icing_sfip_lir_com | refused |  | cld_diags_mod.x90 |  |
| cloud__low_cloud_base_altitude | refused |  | cld_diags_mod.x90 | ls_and_jedi, ral_ls_and_jedi, var_ops |
| cloud__cloud_fraction_below_1000feet_asl | refused |  | cld_diags_mod.x90 | oper_nwp_gl |

### convection

| id | port | note | sent by | suite files |
|---|---|---|---|---|
| convection__dth_conv_noshal | refused |  | conv_diags_mod.x90 | ls_and_jedi, var_ops |
| convection__dt_conv | written | conv_gr | comorph_diags_mod.x90, conv_diags_mod.x90, conv_ll_alg_mod.x90 |  |
| convection__dmv_conv | written | conv_gr | comorph_diags_mod.x90, conv_diags_mod.x90, conv_ll_alg_mod.x90 |  |
| convection__dmv_conv_noshal | refused |  | conv_diags_mod.x90 | ls_and_jedi, var_ops |
| convection__dmcl_conv | written | conv_gr | comorph_diags_mod.x90, conv_diags_mod.x90 | oper_nwp_gl |
| convection__dms_conv | written | conv_gr | comorph_diags_mod.x90, conv_diags_mod.x90 |  |
| convection__dbcf_conv | written | conv_gr | cld_incs_mod.x90, comorph_diags_mod.x90, conv_diags_mod.x90 |  |
| convection__dcfl_conv | written | conv_gr | cld_incs_mod.x90, comorph_diags_mod.x90, conv_diags_mod.x90 |  |
| convection__dcff_conv | written | conv_gr | cld_incs_mod.x90, comorph_diags_mod.x90, conv_diags_mod.x90 |  |
| convection__du_conv | written | conv_gr | comorph_diags_mod.x90, conv_diags_mod.x90 |  |
| convection__dv_conv | written | conv_gr | comorph_diags_mod.x90, conv_diags_mod.x90 |  |
| convection__cca | written | conv_gr | comorph_diags_mod.x90, conv_diags_mod.x90 | gal_nwp |
| convection__cca_unadjusted | refused |  | conv_diags_mod.x90 |  |
| convection__cca_2d | written | conv_gr | comorph_diags_mod.x90, conv_diags_mod.x90 | name, oper_nwp_gl |
| convection__lowest_cca_2d | refused |  | comorph_diags_mod.x90, conv_diags_mod.x90 | oper_nwp_gl |
| convection__ccw | written | conv_gr | comorph_diags_mod.x90, conv_diags_mod.x90 |  |
| convection__ccw_unadjusted | refused |  | conv_diags_mod.x90 |  |
| convection__massflux_up | written | conv_gr | comorph_diags_mod.x90, conv_diags_mod.x90 | gal_nwp, idealised, idealised1 |
| convection__massflux_up_half | refused |  | comorph_diags_mod.x90, conv_diags_mod.x90 | var_ops |
| convection__massflux_up_cmpta | refused |  | conv_diags_mod.x90 | ls_and_jedi |
| convection__massflux_down | written | conv_gr | comorph_diags_mod.x90, conv_diags_mod.x90 | gal_nwp |
| convection__entrain_up | refused |  | comorph_diags_mod.x90, conv_diags_mod.x90 |  |
| convection__entrain_down | refused |  | comorph_diags_mod.x90, conv_diags_mod.x90 |  |
| convection__detrain_up | refused |  | comorph_diags_mod.x90, conv_diags_mod.x90 |  |
| convection__detrain_down | refused |  | comorph_diags_mod.x90, conv_diags_mod.x90 |  |
| convection__dd_dt | refused |  | conv_diags_mod.x90 |  |
| convection__dd_dq | refused |  | conv_diags_mod.x90 |  |
| convection__conv_rain | written | conv_gr | comorph_diags_mod.x90, conv_diags_mod.x90, conv_ll_alg_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, idealised, idealised1, name, oper_nwp_gl |
| convection__conv_snow | written | conv_gr | comorph_diags_mod.x90, conv_diags_mod.x90, conv_ll_alg_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, name, oper_nwp_gl |
| convection__conv_prec | from XML | of convection__conv_rain, convection__conv_snow | the XML | gal_clim, gal_clim_chem, gal_nwp |
| convection__conv_rain_acc | from XML | of convection__conv_rain | the XML | oper_nwp_gl, ver |
| convection__conv_snow_acc | from XML | of convection__conv_snow | the XML | oper_nwp_gl, ver |
| convection__conv_prec_acc | from XML | of convection__conv_rain, convection__conv_snow | the XML |  |
| convection__conv_rain_3d | written | conv_gr | comorph_diags_mod.x90, conv_diags_mod.x90 |  |
| convection__conv_snow_3d | written | conv_gr | comorph_diags_mod.x90, conv_diags_mod.x90 |  |
| convection__conv_ppn_frac | refused |  | comorph_diags_mod.x90 |  |
| convection__deep_dt | refused |  | conv_diags_mod.x90 |  |
| convection__deep_dq | refused |  | conv_diags_mod.x90 |  |
| convection__deep_massflux | refused |  | conv_diags_mod.x90 |  |
| convection__deep_tops | refused |  | conv_diags_mod.x90 |  |
| convection__deep_prec | refused |  | conv_diags_mod.x90 | gal_clim, gal_clim_chem |
| convection__deep_in_col | refused |  | conv_diags_mod.x90 |  |
| convection__deep_term | refused |  | conv_diags_mod.x90 |  |
| convection__deep_cfl_limited | refused |  | conv_diags_mod.x90 |  |
| convection__shallow_dt | refused |  | conv_diags_mod.x90 |  |
| convection__shallow_dq | refused |  | conv_diags_mod.x90 |  |
| convection__shallow_massflux | refused |  | conv_diags_mod.x90 |  |
| convection__shallow_prec | refused |  | conv_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp |
| convection__shallow_in_col | refused |  | conv_diags_mod.x90 | gal_nwp |
| convection__mid_dt | refused |  | conv_diags_mod.x90 |  |
| convection__mid_dq | refused |  | conv_diags_mod.x90 |  |
| convection__mid_massflux | refused |  | conv_diags_mod.x90 |  |
| convection__mid_prec | refused |  | conv_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp |
| convection__mid_in_col | refused |  | conv_diags_mod.x90 | gal_nwp |
| convection__mid_cfl_limited | refused |  | conv_diags_mod.x90 | gal_nwp |
| convection__cape_diluted | written | conv_gr | comorph_diags_mod.x90, conv_diags_mod.x90 |  |
| convection__cape_undilute | refused |  | bl_exp_diags_mod.f90 |  |
| convection__cape_timescale | refused |  | conv_diags_mod.x90 |  |
| convection__freeze_level | refused |  | conv_diags_mod.x90 |  |
| convection__cv_base | written | conv_gr | comorph_diags_mod.x90, conv_diags_mod.x90 | idealised, idealised1 |
| convection__cv_top | written | conv_gr | comorph_diags_mod.x90, conv_diags_mod.x90 | idealised, idealised1 |
| convection__pres_lowest_cv_base | refused |  | comorph_diags_mod.x90, conv_diags_mod.x90 | oper_nwp_gl |
| convection__pres_lowest_cv_top | refused |  | comorph_diags_mod.x90, conv_diags_mod.x90 | oper_nwp_gl |
| convection__pres_cv_base | refused |  | comorph_diags_mod.x90, conv_diags_mod.x90 | gal_nwp, name |
| convection__pres_cv_top | refused |  | comorph_diags_mod.x90, conv_diags_mod.x90 | gal_nwp, name |
| convection__conv_cloud_base_icao_height | refused |  | comorph_diags_mod.x90, conv_diags_mod.x90 | oper_nwp_gl |
| convection__conv_cloud_top_icao_height | refused |  | comorph_diags_mod.x90, conv_diags_mod.x90 | oper_nwp_gl |
| convection__lowest_conv_cloud_base_icao_height | refused |  | comorph_diags_mod.x90, conv_diags_mod.x90 | oper_nwp_gl |
| convection__lowest_conv_cloud_top_icao_height | refused |  | comorph_diags_mod.x90, conv_diags_mod.x90 | oper_nwp_gl |
| convection__lowest_cv_base | refused |  | comorph_diags_mod.x90, conv_diags_mod.x90 |  |
| convection__lowest_cv_top | refused |  | comorph_diags_mod.x90, conv_diags_mod.x90 |  |
| convection__cv_base | written | conv_gr | comorph_diags_mod.x90, conv_diags_mod.x90 | idealised, idealised1 |
| convection__cv_top | written | conv_gr | comorph_diags_mod.x90, conv_diags_mod.x90 | idealised, idealised1 |

### cosp

| id | port | note | sent by | suite files |
|---|---|---|---|---|
| cosp__sunlit_mask | written | cosp | cosp_diags_mod.x90 | gal_clim, gal_clim_chem |
| cosp__calipso_low_cloud | written | cosp | cosp_diags_mod.x90 | gal_clim, gal_clim_chem |
| cosp__calipso_low_cloud_mask | written | cosp | cosp_diags_mod.x90 | gal_clim, gal_clim_chem |
| cosp__calipso_mid_cloud | written | cosp | cosp_diags_mod.x90 | gal_clim, gal_clim_chem |
| cosp__calipso_mid_cloud_mask | written | cosp | cosp_diags_mod.x90 | gal_clim, gal_clim_chem |
| cosp__calipso_high_cloud | written | cosp | cosp_diags_mod.x90 | gal_clim, gal_clim_chem |
| cosp__calipso_high_cloud_mask | written | cosp | cosp_diags_mod.x90 | gal_clim, gal_clim_chem |
| cosp__isccp_ctp_tau | written | cosp | cosp_diags_mod.x90 | gal_clim, gal_clim_chem |
| cosp__calipso_cf_40_lvls_liq | written | cosp | cosp_diags_mod.x90 | gal_clim, gal_clim_chem |
| cosp__calipso_cf_40_lvls_ice | written | cosp | cosp_diags_mod.x90 | gal_clim, gal_clim_chem |
| cosp__calipso_cf_40_lvls_undet | written | cosp | cosp_diags_mod.x90 | gal_clim, gal_clim_chem |
| cosp__calipso_cf_40_lvls_mask | written | cosp | cosp_diags_mod.x90 | gal_clim, gal_clim_chem |
| cosp__calipso_total_backscatter | written | cosp | cosp_diags_mod.x90 |  |
| cosp__calipso_cfad_sr_40_lvls | written | cosp | cosp_diags_mod.x90 | gal_clim, gal_clim_chem |
| cosp__cloud_thermal_absorptivity | written | cosp | cosp_diags_mod.x90 | gal_clim, gal_clim_chem |
| cosp__cloud_solar_extinction | written | cosp | cosp_diags_mod.x90 | gal_clim, gal_clim_chem |

### diffusion

| id | port | note | sent by | suite files |
|---|---|---|---|---|
| diffusion__dtheta_smag | refused |  | smagorinsky_alg_mod.X90 |  |
| diffusion__dmv_smag | refused |  | smagorinsky_alg_mod.X90 |  |
| diffusion__dmcl_smag | refused |  | smagorinsky_alg_mod.X90 |  |
| diffusion__dtheta_smag_pc2 | refused |  | smagorinsky_alg_mod.X90 |  |
| diffusion__dmv_smag_pc2 | refused |  | smagorinsky_alg_mod.X90 |  |
| diffusion__dmcl_smag_pc2 | refused |  | smagorinsky_alg_mod.X90 |  |
| diffusion__dcfl_smag_pc2 | refused |  | cld_incs_mod.x90, smagorinsky_alg_mod.X90 |  |
| diffusion__dbcf_smag_pc2 | refused |  | cld_incs_mod.x90, smagorinsky_alg_mod.X90 |  |

### electric

| id | port | note | sent by | suite files |
|---|---|---|---|---|
| electric__flash_potential | refused |  | electric_main_diags_mod.x90 |  |
| electric__gwp | refused |  | electric_main_diags_mod.x90 |  |
| electric__tiwp | refused |  | electric_main_diags_mod.x90 |  |
| electric__total_flash_rate | refused |  | electric_main_diags_mod.x90 |  |
| electric__num_lightning_flashes | refused |  | electric_main_diags_mod.x90 |  |
| electric__graupel_flux_flash_rate | refused |  | electric_main_diags_mod.x90 |  |
| electric__total_column_ice_flash_rate | refused |  | electric_main_diags_mod.x90 |  |
| electric__storm_field_indicator | refused |  | electric_main_diags_mod.x90 |  |

### forcing

| id | port | note | sent by | suite files |
|---|---|---|---|---|
| forcing__dtheta_force | refused |  | external_forcing_alg_mod.X90 | idealised, idealised1 |
| forcing__dt_force | refused | XML, of forcing__dtheta_force, exner_wth_n; not written: forcing__dtheta_force | the XML | idealised, idealised1 |
| forcing__du_force | refused |  | external_forcing_diagnostics.f90 |  |
| forcing__dv_force | refused |  | external_forcing_diagnostics.f90 |  |
| forcing__dw_force | refused |  | external_forcing_diagnostics.f90 |  |

### microphysics

| id | port | note | sent by | suite files |
|---|---|---|---|---|
| microphysics__dtheta_mphys | written | mphys, casim | casim_diagnostics_mod.x90, mphys_diagnostics_mod.x90 |  |
| microphysics__dt_mphys | refused |  | casim_diagnostics_mod.x90, mphys_diagnostics_mod.x90 |  |
| microphysics__dmv_mphys | written | mphys, casim | casim_diagnostics_mod.x90, mphys_diagnostics_mod.x90 |  |
| microphysics__dmcl_mphys | written | mphys, casim | casim_diagnostics_mod.x90, mphys_diagnostics_mod.x90 |  |
| microphysics__dmci_mphys | written | mphys, casim | casim_diagnostics_mod.x90, mphys_diagnostics_mod.x90 |  |
| microphysics__dmr_mphys | written | mphys, casim | casim_diagnostics_mod.x90, mphys_diagnostics_mod.x90 |  |
| microphysics__dms_mphys | written | mphys, casim | casim_diagnostics_mod.x90, mphys_diagnostics_mod.x90 |  |
| microphysics__dmg_mphys | written | mphys, casim | casim_diagnostics_mod.x90, mphys_diagnostics_mod.x90 |  |
| microphysics__dbcf_mphys | written | mphys | cld_incs_mod.x90, mphys_diagnostics_mod.x90 |  |
| microphysics__dcfl_mphys | written | mphys | cld_incs_mod.x90, mphys_diagnostics_mod.x90 |  |
| microphysics__dcff_mphys | written | mphys | cld_incs_mod.x90, mphys_diagnostics_mod.x90 |  |
| microphysics__lsca_2d | written | mphys, casim | casim_diagnostics_mod.x90, mphys_diagnostics_mod.x90 |  |
| microphysics__ls_rain | written | mphys_rain, casim | casim_diagnostics_mod.x90, comorph_diags_mod.x90, mphys_diagnostics_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, name, oper_nwp_gl, ral |
| microphysics__ls_snow | written | mphys_rain, casim | casim_diagnostics_mod.x90, comorph_diags_mod.x90, mphys_diagnostics_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, name, oper_nwp_gl, ral |
| microphysics__ls_graup | written | mphys, casim | casim_diagnostics_mod.x90, mphys_diagnostics_mod.x90 | ral |
| microphysics__snow_no_graup | from XML | of microphysics__ls_snow, microphysics__ls_graup | the XML |  |
| microphysics__ls_prec | from XML | of microphysics__ls_rain, microphysics__ls_snow | the XML | gal_clim, gal_clim_chem, gal_nwp, idealised, idealised1, ral |
| microphysics__ls_rain_acc | from XML | of microphysics__ls_rain | the XML | oper_nwp_gl, ver |
| microphysics__ls_snow_acc | from XML | of microphysics__ls_snow | the XML | oper_nwp_gl, ver |
| microphysics__ls_graup_acc | from XML | of microphysics__ls_graup | the XML |  |
| microphysics__ls_prec_acc | from XML | of microphysics__ls_rain, microphysics__ls_snow | the XML |  |
| microphysics__ls_rain_3d | written | mphys, casim | casim_diagnostics_mod.x90, mphys_diagnostics_mod.x90 |  |
| microphysics__ls_snow_3d | written | mphys, casim | casim_diagnostics_mod.x90, mphys_diagnostics_mod.x90 |  |
| microphysics__ls_graup_3d | refused |  | casim_diagnostics_mod.x90 |  |
| microphysics__superc_liq | refused |  | casim_diagnostics_mod.x90, mphys_diagnostics_mod.x90 |  |
| microphysics__superc_rain | refused |  | casim_diagnostics_mod.x90, mphys_diagnostics_mod.x90 |  |
| microphysics__autoconv | written | mphys | mphys_diagnostics_mod.x90 |  |
| microphysics__accretion | written | mphys | mphys_diagnostics_mod.x90 |  |
| microphysics__rim_cry | written | mphys | mphys_diagnostics_mod.x90 |  |
| microphysics__rim_agg | written | mphys | mphys_diagnostics_mod.x90 |  |
| microphysics__tnuc | written | mphys | mphys_diagnostics_mod.x90 | gal_clim, gal_clim_chem |
| microphysics__sfwater | refused |  | mphys_diagnostics_mod.x90 |  |
| microphysics__sfrain | refused |  | mphys_diagnostics_mod.x90 |  |
| microphysics__sfsnow | refused |  | mphys_diagnostics_mod.x90 |  |
| microphysics__refl_tot | refused |  | casim_diagnostics_mod.x90, mphys_diagnostics_mod.x90 |  |
| microphysics__refl_1km | refused |  | casim_diagnostics_mod.x90, mphys_diagnostics_mod.x90 | ral |
| microphysics__max_refl_tmp | refused | XML, of microphysics__refl_tot; not written: microphysics__refl_tot | the XML |  |
| microphysics__refl_comp | refused | XML, of microphysics__refl_tot; not written: microphysics__refl_tot | the XML | ral |

### orographic_drag

| id | port | note | sent by | suite files |
|---|---|---|---|---|
| orographic_drag__dtheta_orographic_drag | refused |  | orographic_drag_diags_mod.x90 |  |
| orographic_drag__dtemp_orographic_drag | refused |  | orographic_drag_diags_mod.x90 |  |
| orographic_drag__dtemp_orog_blk | refused |  | orographic_drag_diags_mod.x90 |  |
| orographic_drag__dtemp_orog_gwd | refused |  | orographic_drag_diags_mod.x90 |  |
| orographic_drag__du_orographic_drag | refused |  | orographic_drag_diags_mod.x90 |  |
| orographic_drag__du_orog_blk | refused |  | orographic_drag_diags_mod.x90 |  |
| orographic_drag__du_orog_gwd | refused |  | orographic_drag_diags_mod.x90 |  |
| orographic_drag__dv_orographic_drag | refused |  | orographic_drag_diags_mod.x90 |  |
| orographic_drag__dv_orog_blk | refused |  | orographic_drag_diags_mod.x90 |  |
| orographic_drag__dv_orog_gwd | refused |  | orographic_drag_diags_mod.x90 |  |
| orographic_drag__dudt_orographic_drag | refused | XML, of orographic_drag__du_orographic_drag; not written: orographic_drag__du_orographic_drag | the XML | gal_nwp |
| orographic_drag__dudt_orog_blk | refused | XML, of orographic_drag__du_orog_blk; not written: orographic_drag__du_orog_blk | the XML |  |
| orographic_drag__dudt_orog_gwd | refused | XML, of orographic_drag__du_orog_gwd; not written: orographic_drag__du_orog_gwd | the XML |  |
| orographic_drag__dvdt_orographic_drag | refused | XML, of orographic_drag__dv_orographic_drag; not written: orographic_drag__dv_orographic_drag | the XML | gal_nwp |
| orographic_drag__dvdt_orog_blk | refused | XML, of orographic_drag__dv_orog_blk; not written: orographic_drag__dv_orog_blk | the XML |  |
| orographic_drag__dvdt_orog_gwd | refused | XML, of orographic_drag__dv_orog_gwd; not written: orographic_drag__dv_orog_gwd | the XML |  |
| orographic_drag__taux_orog_blk | refused |  | orographic_drag_diags_mod.x90 |  |
| orographic_drag__taux_orog_gwd | refused |  | orographic_drag_diags_mod.x90 | oper_nwp_gl |
| orographic_drag__taux_orographic_drag | refused | XML, of orographic_drag__taux_orog_blk, orographic_drag__taux_orog_gwd; not written: orographic_drag__taux_orog_blk, orographic_drag__taux_orog_gwd | the XML | gal_nwp, oper_nwp_gl |
| orographic_drag__tauy_orog_blk | refused |  | orographic_drag_diags_mod.x90 |  |
| orographic_drag__tauy_orog_gwd | refused |  | orographic_drag_diags_mod.x90 | oper_nwp_gl |
| orographic_drag__tauy_orographic_drag | refused | XML, of orographic_drag__tauy_orog_blk, orographic_drag__tauy_orog_gwd; not written: orographic_drag__tauy_orog_blk, orographic_drag__tauy_orog_gwd | the XML | gal_nwp, oper_nwp_gl |
| orographic_drag__sd_orog | refused |  | orographic_drag_diags_mod.x90 |  |

### plev

| id | port | note | sent by | suite files |
|---|---|---|---|---|
| plev__heaviside | refused |  | pres_lev_diags_alg_mod.x90 | gal_clim, gal_clim_chem |
| plev__temp | refused |  | pres_lev_diags_alg_mod.x90 | oper_nwp_gl, ver |
| plev__temp_clim | refused |  | pres_lev_diags_alg_mod.x90 | gal_clim, gal_clim_chem |
| plev__thetaw | refused |  | pres_lev_diags_alg_mod.x90 | oper_nwp_gl |
| plev__u | refused |  | pres_lev_diags_alg_mod.x90 | oper_nwp_gl, ver |
| plev__u_clim | refused |  | pres_lev_diags_alg_mod.x90 | gal_clim, gal_clim_chem |
| plev__v | refused |  | pres_lev_diags_alg_mod.x90 | oper_nwp_gl, ver |
| plev__v_clim | refused |  | pres_lev_diags_alg_mod.x90 | gal_clim, gal_clim_chem |
| plev__w | refused |  | pres_lev_diags_alg_mod.x90 | oper_nwp_gl, ver |
| plev__w_clim | refused |  | pres_lev_diags_alg_mod.x90 | gal_clim, gal_clim_chem |
| plev__omega_clim | refused |  | pres_lev_diags_alg_mod.x90 | gal_clim, gal_clim_chem |
| plev__geopot | refused |  | pres_lev_diags_alg_mod.x90 | oper_nwp_gl, ver |
| plev__geopot_clim | refused |  | pres_lev_diags_alg_mod.x90 | gal_clim, gal_clim_chem |
| plev__mv_clim | refused |  | pres_lev_diags_alg_mod.x90 |  |
| plev__qv_clim | refused |  | pres_lev_diags_alg_mod.x90 | gal_clim, gal_clim_chem |
| plev__rh_ice | refused |  | rh_diag_alg_mod.x90 | oper_nwp_gl, ver |
| plev__rh_ice_clim | refused |  | rh_diag_alg_mod.x90 | gal_clim, gal_clim_chem |
| plev__rh_water | refused |  | rh_diag_alg_mod.x90 | oper_nwp_gl, ver |
| plev__xi3 | refused |  | diagnostics_calc_mod.F90 | gal_clim, gal_clim_chem, ver |
| plev__pv | refused |  | diagnostics_calc_mod.F90 |  |
| plev__uu_clim | refused | XML, of plev__u_clim; not written: plev__u_clim | the XML | gal_clim, gal_clim_chem |
| plev__uv_clim | refused | XML, of plev__u_clim, plev__v_clim; not written: plev__u_clim, plev__v_clim | the XML | gal_clim, gal_clim_chem |
| plev__uom_clim | refused | XML, of plev__u_clim, plev__omega_clim; not written: plev__u_clim, plev__omega_clim | the XML | gal_clim, gal_clim_chem |
| plev__ut_clim | refused | XML, of plev__u_clim, plev__temp_clim; not written: plev__u_clim, plev__temp_clim | the XML | gal_clim, gal_clim_chem |
| plev__vv_clim | refused | XML, of plev__v_clim; not written: plev__v_clim | the XML | gal_clim, gal_clim_chem |
| plev__vom_clim | refused | XML, of plev__v_clim, plev__omega_clim; not written: plev__v_clim, plev__omega_clim | the XML | gal_clim, gal_clim_chem |
| plev__vt_clim | refused | XML, of plev__v_clim, plev__temp_clim; not written: plev__v_clim, plev__temp_clim | the XML | gal_clim, gal_clim_chem |
| plev__omom_clim | refused | XML, of plev__omega_clim; not written: plev__omega_clim | the XML | gal_clim, gal_clim_chem |
| plev__omt_clim | refused | XML, of plev__omega_clim, plev__temp_clim; not written: plev__omega_clim, plev__temp_clim | the XML | gal_clim, gal_clim_chem |
| plev__tt_clim | refused | XML, of plev__temp_clim; not written: plev__temp_clim | the XML | gal_clim, gal_clim_chem |

### processed

| id | port | note | sent by | suite files |
|---|---|---|---|---|
| processed__sea_ice_pensolar | refused | XML, of seaice__sea_ice_pensolar, seaice__sea_ice_fraction; not written: seaice__sea_ice_fraction | the XML |  |
| processed__dtheta_slow | refused |  | si_diagnostics_mod.x90 |  |
| processed__dtheta_tot | refused |  | si_diagnostics_mod.x90 |  |
| processed__dt_tot | refused |  | si_diagnostics_mod.x90 |  |
| processed__dmv_methox | refused |  | methox_alg_mod.x90 |  |
| processed__dmv_tot | refused |  | si_diagnostics_mod.x90 |  |
| processed__dmcl_tot | refused |  | si_diagnostics_mod.x90 |  |
| processed__dms_tot | refused |  | si_diagnostics_mod.x90 |  |
| processed__dmci_tot | refused |  | si_diagnostics_mod.x90 |  |
| processed__dbcf_tot | refused |  | cld_incs_mod.x90 |  |
| processed__dcfl_tot | refused |  | cld_incs_mod.x90 |  |
| processed__dcff_tot | refused |  | cld_incs_mod.x90 |  |
| processed__du_tot | refused |  | si_diagnostics_mod.x90 |  |
| processed__dv_tot | refused |  | si_diagnostics_mod.x90 |  |
| processed__dw_tot | refused |  | si_diagnostics_mod.x90 |  |
| processed__tot_col_dry_air_mass | refused |  | diagnostic_alg_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, oper_nwp_gl, ral |
| processed__tot_col_m_v | refused |  | diagnostic_alg_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, ral |
| processed__tot_col_m_cl | refused |  | diagnostic_alg_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, idealised, idealised1, oper_nwp_gl, ral |
| processed__tot_col_m_r | refused |  | diagnostic_alg_mod.x90 | gal_clim, gal_clim_chem, gal_nwp |
| processed__tot_col_m_ci | refused |  | diagnostic_alg_mod.x90 | ral |
| processed__tot_col_m_s | refused |  | diagnostic_alg_mod.x90 | gal_clim, gal_clim_chem, ral |
| processed__tot_col_m_cf | refused | XML, of processed__tot_col_m_ci, processed__tot_col_m_s; not written: processed__tot_col_m_ci, processed__tot_col_m_s | diagnostic_alg_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, oper_nwp_gl |
| processed__tot_col_m_g | refused |  | diagnostic_alg_mod.x90 | gal_clim, gal_clim_chem |
| processed__tot_col_wetplusdry_mass | refused |  | diagnostic_alg_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, oper_nwp_gl, ral |
| processed__tot_col_int_energy | refused |  | diagnostic_alg_mod.x90 |  |
| processed__tot_col_pot_energy | refused |  | diagnostic_alg_mod.x90 |  |
| processed__tot_col_pot_energy_gr | refused |  | diagnostic_alg_mod.x90 |  |
| processed__tot_col_uv_kinetic_energy | refused |  | diagnostic_alg_mod.x90 |  |
| processed__tot_col_w_kinetic_energy | refused |  | diagnostic_alg_mod.x90 |  |
| processed__tot_col_kinetic_energy | refused | XML, of processed__tot_col_uv_kinetic_energy, processed__tot_col_w_kinetic_energy; not written: processed__tot_col_uv_kinetic_energy, processed__tot_col_w_kinetic_energy | diagnostic_alg_mod.x90 |  |
| processed__tot_col_encorr | refused |  | diagnostic_alg_mod.x90 | gal_clim, gal_clim_chem |
| processed__m_tot | from XML | of m_v, m_cl, m_ci, m_r, m_s, m_g | the XML | idealised, idealised1 |
| processed__qv | from XML | of m_v, m_cl, m_ci, m_r, m_s, m_g | the XML | gal_clim, gal_clim_chem, gal_nwp, name, oper_nwp_gl, ral_ls_and_jedi, var_ops |
| processed__qcl | from XML | of m_cl, m_v, m_ci, m_r, m_s, m_g | the XML | gal_clim, gal_clim_chem, gal_nwp, oper_nwp_gl, ral_ls_and_jedi, var_ops |
| processed__qci | from XML | of m_ci, m_v, m_cl, m_r, m_s, m_g | the XML | ral_ls_and_jedi |
| processed__qcf | from XML | of m_ci, m_s, m_v, m_cl, m_r, m_g | the XML | gal_clim, gal_clim_chem, gal_nwp, oper_nwp_gl, var_ops |
| processed__qrain | from XML | of m_r, m_v, m_cl, m_ci, m_s, m_g | the XML | gal_clim, gal_clim_chem, oper_nwp_gl |
| processed__qsnow | from XML | of m_s, m_v, m_cl, m_ci, m_r, m_g | the XML |  |
| processed__qgraup | from XML | of m_g, m_v, m_cl, m_ci, m_r, m_s | the XML |  |
| processed__qcloud | from XML | of m_cl, m_v, m_ci, m_r, m_s, m_g | the XML |  |
| processed__qtotal | from XML | of m_v, m_cl, m_ci, m_r, m_s, m_g | the XML |  |
| processed__rh_water | refused |  | rh_diag_alg_mod.x90 |  |
| processed__rh_ice | refused |  | rh_diag_alg_mod.x90 | oper_nwp_gl |
| processed__freeze_lev | refused |  | freeze_lev_alg_mod.x90 | oper_nwp_gl |
| processed__zenith_total_delay | refused |  | zenith_delay_alg_mod.x90 | oper_nwp_gl |
| processed__wbig | refused |  | diagnostic_alg_mod.x90 | gal_clim, gal_clim_chem |
| processed__pressure_in_w3 | written | derived | diagnostic_alg_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, idealised, idealised1, ls_and_jedi, name, oper_nwp_gl, ral_ls_and_jedi, var_ops |
| processed__pressure_in_wth | written | derived | diagnostic_alg_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, idealised, idealised1, ls_and_jedi, oper_nwp_gl, ral_ls_and_jedi, var_ops |
| processed__pstar | from XML | of processed__pressure_in_wth | the XML | gal_clim, gal_clim_chem, gal_nwp, ls_and_jedi, name, oper_nwp_gl, ral_ls_and_jedi, var_ops |
| processed__pmsl | refused |  | pmsl_alg_mod.x90 | gal_clim, gal_clim_chem, ls_and_jedi, name, oper_nwp_gl, ral, ral_ls_and_jedi, var_ops, ver |
| processed__pmsl_unsmooth | refused |  | pmsl_alg_mod.x90 |  |
| processed__radius | from XML | of height_w3 | the XML |  |
| processed__r2rho | from XML | of height_w3, wetrho_in_w3 | the XML | oper_nwp_gl, var_ops |
| processed__temperature | from XML | of theta, exner_in_wth | the XML | gal_nwp, idealised, idealised1, name |
| processed__omega | from XML | of wetrho_in_wth, w_in_wth | the XML |  |
| processed__total_rain | from XML | of microphysics__ls_rain, convection__conv_rain | the XML | gal_clim, gal_clim_chem, gal_nwp |
| processed__total_snow | from XML | of microphysics__ls_snow, convection__conv_snow | the XML | gal_clim, gal_clim_chem, gal_nwp |
| processed__total_prec | from XML | of microphysics__ls_rain, microphysics__ls_snow, convection__conv_rain, convection__conv_snow | the XML | gal_clim, gal_clim_chem, gal_nwp, idealised, idealised1, oper_nwp_gl |
| processed__total_rain_acc | from XML | of microphysics__ls_rain, convection__conv_rain | the XML |  |
| processed__total_snow_acc | from XML | of microphysics__ls_snow, convection__conv_snow | the XML |  |
| processed__total_prec_acc | from XML | of microphysics__ls_rain, microphysics__ls_snow, convection__conv_rain, convection__conv_snow | the XML | gal_clim, gal_clim_chem, ver |
| processed__virtual_theta | from XML | of theta, m_v, m_cl, m_ci, m_r, m_s, m_g | the XML | idealised, idealised1 |
| processed__pv_on_theta_levs | refused |  | diagnostics_calc_mod.F90, pv_surface_diags_alg_mod.x90 | oper_nwp_gl |
| processed__theta_on_pv2 | refused |  | diagnostics_calc_mod.F90, pv_surface_diags_alg_mod.x90 | oper_nwp_gl |
| processed__u50m | refused |  | height_lev_diags_alg_mod.x90 | oper_nwp_gl |
| processed__v50m | refused |  | height_lev_diags_alg_mod.x90 | oper_nwp_gl |
| processed__sw_aer_optical_depth_rts | refused | XML, of radiation__sw_aer_optical_depth_rts; not written: radiation__sw_aer_optical_depth_rts | the XML | gal_clim, gal_clim_chem, gal_nwp, oper_nwp_gl |
| processed__lw_aer_optical_depth_rts | refused | XML, of radiation__lw_aer_optical_depth_rts; not written: radiation__lw_aer_optical_depth_rts | the XML | gal_clim, gal_clim_chem, gal_nwp |
| processed__trop_level | written | tropopause | locate_tropopause_alg_mod.x90 | gal_clim_chem |

### radiation

| id | port | note | sent by | suite files |
|---|---|---|---|---|
| radiation__dtheta_rad | written | radiation | radiation_diags_mod.x90 |  |
| radiation__sw_temperature_incr | refused |  | radiation_diags_mod.x90 |  |
| radiation__sw_heating_rate | written | radiation | radiation_diags_mod.x90 | idealised, idealised1 |
| radiation__lw_temperature_incr | refused |  | radiation_diags_mod.x90 |  |
| radiation__lw_heating_rate | written | radiation | radiation_diags_mod.x90 | idealised, idealised1 |
| radiation__cos_zenith_angle | written | radiation | radiation_diags_mod.x90 |  |
| radiation__lit_fraction | written | radiation | radiation_diags_mod.x90 |  |
| radiation__sw_direct_toa | refused |  | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, idealised, idealised1, oper_nwp_gl, ral |
| radiation__sw_up_toa | refused |  | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, idealised, idealised1, oper_nwp_gl, ral |
| radiation__sw_down_surf | written | radiation | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, idealised, idealised1, ral |
| radiation__sw_direct_surf | written | radiation | radiation_diags_mod.x90 |  |
| radiation__sw_diffuse_surf | refused |  | radiation_diags_mod.x90 |  |
| radiation__sw_down_blue_surf | written | radiation | radiation_diags_mod.x90 |  |
| radiation__sw_direct_blue_surf | written | radiation | radiation_diags_mod.x90 |  |
| radiation__sw_up_surf | refused |  | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, idealised, idealised1 |
| radiation__sw_up_tile | written | radiation | radiation_diags_mod.x90 |  |
| radiation__sw_net_surf | refused |  | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, oper_nwp_gl, ral |
| radiation__lw_up_toa | refused |  | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, idealised, idealised1, ral |
| radiation__lw_up_clear_toa | refused | XML, of radiation__lw_up_clear_toa_rts, radiation__lw_up_surf, radiation__lw_up_surf_rts; not written: radiation__lw_up_clear_toa_rts, radiation__lw_up_surf | the XML |  |
| radiation__lw_down_surf | written | radiation | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, idealised, idealised1, ral |
| radiation__lw_up_surf | refused |  | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, idealised, idealised1 |
| radiation__lw_up_clear_surf | refused | XML, of radiation__lw_up_clear_surf_rts, radiation__lw_up_surf, radiation__lw_up_surf_rts; not written: radiation__lw_up_clear_surf_rts, radiation__lw_up_surf | the XML |  |
| radiation__lw_net_surf | refused |  | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, ral |
| radiation__lw_net_skyview_incr | refused |  | radiation_diags_mod.x90 |  |
| radiation__slope_angle | written | illuminate | illuminate_alg_mod.x90 |  |
| radiation__slope_aspect | written | illuminate | illuminate_alg_mod.x90 |  |
| radiation__skyview | written | illuminate | illuminate_alg_mod.x90 | ral |
| radiation__horizon_angle | written | illuminate | illuminate_alg_mod.x90 |  |
| radiation__horizon_aspect | written | illuminate | illuminate_alg_mod.x90 |  |
| radiation__sw_heating_rate_rts | written | radiation | radiation_diags_mod.x90 |  |
| radiation__lw_heating_rate_rts | written | radiation | radiation_diags_mod.x90 |  |
| radiation__cos_zenith_angle_rts | written | radiation | radiation_diags_mod.x90 |  |
| radiation__lit_fraction_rts | written | radiation | radiation_diags_mod.x90 |  |
| radiation__stellar_irradiance_rts | written | radiation | radiation_diags_mod.x90 |  |
| radiation__sin_stellar_declination_rts | written | illuminate | illuminate_alg_mod.x90 |  |
| radiation__stellar_eqn_of_time_rts | written | illuminate | illuminate_alg_mod.x90 |  |
| radiation__orographic_correction_rts | written | radiation | radiation_diags_mod.x90 | ral |
| radiation__sw_direct_orog_incr_rts | refused |  | radiation_diags_mod.x90 | ral |
| radiation__sw_direct_toa_rts | written | radiation | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp |
| radiation__sw_up_toa_rts | written | radiation | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, oper_nwp_gl, ral |
| radiation__sw_down_surf_rts | written | radiation | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp |
| radiation__sw_direct_surf_rts | written | radiation | radiation_diags_mod.x90 | oper_nwp_gl |
| radiation__sw_diffuse_surf_rts | refused |  | radiation_diags_mod.x90 | oper_nwp_gl |
| radiation__sw_down_blue_surf_rts | written | radiation | radiation_diags_mod.x90 |  |
| radiation__sw_direct_blue_surf_rts | written | radiation | radiation_diags_mod.x90 |  |
| radiation__sw_down_uv_surf_rts | refused |  | radiation_diags_mod.x90 | gal_nwp, oper_nwp_gl |
| radiation__sw_direct_uv_surf_rts | refused |  | radiation_diags_mod.x90 | gal_nwp, oper_nwp_gl |
| radiation__sw_up_uv_surf_rts | refused |  | radiation_diags_mod.x90 | gal_nwp, oper_nwp_gl |
| radiation__sw_down_uv_clear_surf_rts | refused |  | radiation_diags_mod.x90 | gal_nwp, oper_nwp_gl |
| radiation__sw_direct_uv_clear_surf_rts | refused |  | radiation_diags_mod.x90 | gal_nwp |
| radiation__sw_up_uv_clear_surf_rts | refused |  | radiation_diags_mod.x90 | gal_nwp |
| radiation__sw_up_surf_rts | written | radiation | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp |
| radiation__sw_net_surf_rts | refused |  | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, ral |
| radiation__sw_up_clear_toa_rts | refused |  | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, oper_nwp_gl, ral |
| radiation__sw_down_clear_surf_rts | refused |  | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp |
| radiation__sw_up_clear_surf_rts | refused |  | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp |
| radiation__sw_up_clean_toa_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__sw_down_clean_surf_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__sw_up_clean_surf_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__sw_up_clear_clean_toa_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__sw_down_clear_clean_surf_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__sw_up_clear_clean_surf_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__sw_direct_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__sw_down_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__sw_up_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__sw_direct_clear_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__sw_down_clear_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__sw_up_clear_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__sw_direct_band_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__sw_down_band_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__sw_up_band_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__sw_direct_clear_band_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__sw_down_clear_band_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__sw_up_clear_band_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__lw_up_toa_rts | written | radiation | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, oper_nwp_gl, ral |
| radiation__lw_down_surf_rts | written | radiation | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, oper_nwp_gl |
| radiation__lw_up_surf_rts | written | radiation | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp |
| radiation__lw_net_surf_rts | refused |  | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, oper_nwp_gl, ral |
| radiation__lw_up_clear_toa_rts | refused |  | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, oper_nwp_gl, ral |
| radiation__lw_down_clear_surf_rts | refused |  | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp |
| radiation__lw_up_clear_surf_rts | refused |  | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp |
| radiation__lw_up_clean_toa_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__lw_down_clean_surf_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__lw_up_clean_surf_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__lw_up_clear_clean_toa_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__lw_down_clear_clean_surf_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__lw_up_clear_clean_surf_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__lw_down_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__lw_up_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__lw_down_clear_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__lw_up_clear_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__lw_down_band_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__lw_up_band_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__lw_down_clear_band_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__lw_up_clear_band_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__photolysis_rates_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__cloud_cover_rts | refused |  | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp |
| radiation__cloud_fraction_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__cloud_droplet_re_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__cloud_top_re_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__cloud_top_weight_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__warm_cloud_top_re_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__warm_cloud_top_re_microns_rts | refused | XML, of radiation__warm_cloud_top_re_rts; not written: radiation__warm_cloud_top_re_rts | the XML | gal_clim, gal_clim_chem, gal_nwp |
| radiation__warm_cloud_top_weight_rts | refused |  | radiation_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp |
| radiation__liq_cloud_frac_rts | refused |  | radiation_diags_mod.x90 | gal_nwp |
| radiation__liq_conv_frac_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__ice_cloud_frac_rts | refused |  | radiation_diags_mod.x90 | gal_nwp |
| radiation__ice_conv_frac_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__liq_cloud_mmr_rts | refused |  | radiation_diags_mod.x90 | gal_nwp |
| radiation__liq_conv_mmr_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__ice_cloud_mmr_rts | refused |  | radiation_diags_mod.x90 | gal_nwp |
| radiation__ice_conv_mmr_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__liq_cloud_path_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__ice_cloud_path_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__cloud_absorptivity_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__cloud_weight_absorptivity_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__cloud_extinction_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__cloud_weight_extinction_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__sw_aer_optical_depth_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__lw_aer_optical_depth_rts | refused |  | radiation_diags_mod.x90 |  |
| radiation__aer_mix_ratio_radinput | refused |  | radiation_diags_mod.x90 |  |
| radiation__aer_sw_abs_radinput | refused |  | radiation_diags_mod.x90 |  |
| radiation__aer_sw_sca_radinput | refused |  | radiation_diags_mod.x90 |  |
| radiation__aer_sw_asy_radinput | refused |  | radiation_diags_mod.x90 |  |
| radiation__aer_lw_abs_radinput | refused |  | radiation_diags_mod.x90 |  |
| radiation__aer_lw_sca_radinput | refused |  | radiation_diags_mod.x90 |  |
| radiation__aer_lw_asy_radinput | refused |  | radiation_diags_mod.x90 |  |
| radiation__pressure_in_layers_radinput | refused |  | radiation_diags_mod.x90 |  |
| radiation__temperature_in_layers_radinput | refused |  | radiation_diags_mod.x90 |  |
| radiation__dry_mass_in_layers_radinput | refused |  | radiation_diags_mod.x90 |  |
| radiation__dry_density_in_layers_radinput | refused |  | radiation_diags_mod.x90 |  |
| radiation__t_layer_boundaries_radinput | refused |  | radiation_diags_mod.x90 |  |
| radiation__h2o_mmr_radinput | refused |  | radiation_diags_mod.x90 |  |
| radiation__o3_mmr_radinput | refused |  | radiation_diags_mod.x90 |  |
| radiation__tile_fraction_radinput | refused |  | radiation_diags_mod.x90 |  |
| radiation__tile_temperature_radinput | refused |  | radiation_diags_mod.x90 |  |
| radiation__tile_lw_albedo_radinput | refused |  | radiation_diags_mod.x90 |  |
| radiation__tile_sw_diffuse_albedo_radinput | refused |  | radiation_diags_mod.x90 |  |
| radiation__tile_sw_direct_albedo_radinput | refused |  | radiation_diags_mod.x90 |  |
| radiation__radiative_cloud_fraction_radinput | refused |  | radiation_diags_mod.x90 |  |
| radiation__liquid_fraction_radinput | refused |  | radiation_diags_mod.x90 |  |
| radiation__frozen_fraction_radinput | refused |  | radiation_diags_mod.x90 |  |
| radiation__liquid_mmr_radinput | refused |  | radiation_diags_mod.x90 |  |
| radiation__frozen_mmr_radinput | refused |  | radiation_diags_mod.x90 |  |
| radiation__ice_no_conc_radinput | refused |  | radiation_diags_mod.x90 |  |
| radiation__cloud_drop_no_conc_radinput | refused |  | radiation_diags_mod.x90 |  |
| radiation__radiative_conv_fraction_radinput | refused |  | radiation_diags_mod.x90 |  |
| radiation__conv_liquid_fraction_radinput | refused |  | radiation_diags_mod.x90 |  |
| radiation__conv_frozen_fraction_radinput | refused |  | radiation_diags_mod.x90 |  |
| radiation__conv_liquid_mmr_radinput | refused |  | radiation_diags_mod.x90 |  |
| radiation__conv_frozen_mmr_radinput | refused |  | radiation_diags_mod.x90 |  |
| radiation__conv_frozen_number_radinput | refused |  | radiation_diags_mod.x90 |  |
| radiation__liquid_rsd_radinput | refused |  | radiation_diags_mod.x90 |  |
| radiation__frozen_rsd_radinput | refused |  | radiation_diags_mod.x90 |  |
| radiation__rand_seed_real_radinput | refused |  | radiation_diags_mod.x90 |  |
| radiation__layer_heat_capacity_radinput | refused |  | radiation_diags_mod.x90 |  |
| radiation__sulphuric_aerosol_radinput | refused |  | radiation_diags_mod.x90 |  |

### seaice

| id | port | note | sent by | suite files |
|---|---|---|---|---|
| seaice__sea_ice_fraction | refused |  | jules_seaice_diags_mod.x90 |  |
| seaice__sea_ice_thickness | written | jules_extra | jules_seaice_diags_mod.x90 |  |
| seaice__sea_ice_temperature | written | jules_extra | jules_seaice_diags_mod.x90 |  |
| seaice__sea_ice_conductivity | written | jules_extra | jules_seaice_diags_mod.x90 |  |
| seaice__sea_ice_pensolar | written | jules_extra | jules_seaice_diags_mod.x90 |  |
| seaice__melt_pond_fraction | written | jules_extra | jules_seaice_diags_mod.x90 |  |
| seaice__melt_pond_depth | written | jules_extra | jules_seaice_diags_mod.x90 |  |
| seaice__ssi_mean_topmelt_heat_flux | refused |  | jules_seaice_diags_mod.x90 | oper_nwp_gl |
| seaice__ice_mean_thickness | refused |  | jules_seaice_diags_mod.x90 |  |
| seaice__ice_mean_temperature | refused |  | jules_seaice_diags_mod.x90 |  |

### snow

| id | port | note | sent by | suite files |
|---|---|---|---|---|
| snow__snow_mass | written | jules_extra | jules_snow_diags_mod.x90 |  |
| snow__grid_snow_mass | written | jules_extra | jules_snow_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, idealised, idealised1, oper_nwp_gl, ral, var_ops |
| snow__snowice_melt | written | jules_extra | jules_snow_diags_mod.x90 |  |
| snow__grid_snowmelt | refused |  | jules_snow_diags_mod.x90 | gal_clim, gal_clim_chem |
| snow__snow_depth | written | jules_extra | jules_snow_diags_mod.x90 |  |
| snow__tile_snow_rgrain | written | jules_extra | jules_snow_diags_mod.x90 |  |
| snow__snowpack_density | written | jules_extra | jules_snow_diags_mod.x90 |  |
| snow__snow_under_canopy | written | jules_extra | jules_snow_diags_mod.x90 |  |
| snow__snow_layer_temp | written | jules_extra | jules_snow_diags_mod.x90 |  |
| snow__snow_layer_thickness | written | jules_extra | jules_snow_diags_mod.x90 |  |
| snow__snow_layer_ice_mass | written | jules_extra | jules_snow_diags_mod.x90 |  |
| snow__snow_layer_liq_mass | written | jules_extra | jules_snow_diags_mod.x90 |  |
| snow__snow_layer_rgrain | written | jules_extra | jules_snow_diags_mod.x90 |  |
| snow__snowpack_density_C3grass | from XML | of snow__snowpack_density | the XML | var_ops |
| snow__n_snow_layers | written | jules_extra | jules_snow_diags_mod.x90 |  |

### soil

| id | port | note | sent by | suite files |
|---|---|---|---|---|
| soil__surface_runoff | written | jules_extra | jules_soil_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp |
| soil__sub_surface_runoff | written | jules_extra | jules_soil_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp |
| soil__soil_moisture_content | refused |  | jules_soil_diags_mod.x90 | gal_nwp, oper_nwp_gl, ral |
| soil__soil_moisture | written | jules_extra | jules_soil_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, name, ral |
| soil__unfrozen_soil_moisture | written | jules_extra | jules_soil_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, name |
| soil__frozen_soil_moisture | written | jules_extra | jules_soil_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp |
| soil__soil_temperature | written | jules_extra | jules_soil_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, ral, ral_ls_and_jedi, var_ops |
| soil__water_table | written | jules_extra | jules_soil_diags_mod.x90 |  |
| soil__soilm_change_lakes | written | lake | lake_water_correction_alg_mod.x90 |  |
| soil__soil_moisture_top_layer | from XML | of soil__soil_moisture | the XML | var_ops |
| soil__soil_moist_wilt | written | jules_extra | jules_soil_diags_mod.x90 | var_ops |
| soil__soil_moist_crit | written | jules_extra | jules_soil_diags_mod.x90 | var_ops |
| soil__soil_moist_sat | written | jules_extra | jules_soil_diags_mod.x90 | var_ops |
| soil__soil_sat_frac | written | jules_extra | jules_soil_diags_mod.x90 |  |
| soil__wetness_under_soil | written | jules_extra | jules_soil_diags_mod.x90 |  |
| soil__inland_basin_flow | written | jules_extra | jules_soil_diags_mod.x90 |  |

### solver

| id | port | note | sent by | suite files |
|---|---|---|---|---|
| solver__dtheta_solv | refused |  | si_diagnostics_mod.x90 |  |
| solver__dt_solv | refused |  | si_diagnostics_mod.x90 |  |
| solver__du_solv | refused |  | si_diagnostics_mod.x90 |  |
| solver__dv_solv | refused |  | si_diagnostics_mod.x90 |  |
| solver__dw_solv | refused |  | si_diagnostics_mod.x90 |  |

### spectral_gwd

| id | port | note | sent by | suite files |
|---|---|---|---|---|
| spectral_gwd__dtheta_spectral_gwd | refused |  | spectral_gwd_diags_mod.x90 |  |
| spectral_gwd__dtemp_spectral_gwd | refused |  | spectral_gwd_diags_mod.x90 |  |
| spectral_gwd__du_spectral_gwd | refused |  | spectral_gwd_diags_mod.x90 |  |
| spectral_gwd__dv_spectral_gwd | refused |  | spectral_gwd_diags_mod.x90 |  |
| spectral_gwd__dudt_spectral_gwd | refused | XML, of spectral_gwd__du_spectral_gwd; not written: spectral_gwd__du_spectral_gwd | the XML |  |
| spectral_gwd__dvdt_spectral_gwd | refused | XML, of spectral_gwd__dv_spectral_gwd; not written: spectral_gwd__dv_spectral_gwd | the XML |  |
| spectral_gwd__tau_east_spectral_gwd | refused |  | spectral_gwd_diags_mod.x90 |  |
| spectral_gwd__tau_south_spectral_gwd | refused |  | spectral_gwd_diags_mod.x90 |  |
| spectral_gwd__tau_west_spectral_gwd | refused |  | spectral_gwd_diags_mod.x90 |  |
| spectral_gwd__tau_north_spectral_gwd | refused |  | spectral_gwd_diags_mod.x90 |  |

### stochastic

| id | port | note | sent by | suite files |
|---|---|---|---|---|
| stochastic__dtheta_spt | refused |  | spt_main_alg_mod.x90 |  |
| stochastic__dmv_spt | refused |  | spt_main_alg_mod.x90 |  |
| stochastic__fp_spt | refused |  | spt_main_alg_mod.x90 |  |
| stochastic__fp_skeb | refused |  | skeb_main_alg_mod.x90 |  |
| stochastic__ndisp | refused |  | skeb_main_alg_mod.x90 |  |
| stochastic__norm_xi | refused |  | skeb_main_alg_mod.x90, skeb_ndisp_alg_mod.x90 |  |
| stochastic__norm_div | refused |  | skeb_main_alg_mod.x90, skeb_ndisp_alg_mod.x90 |  |
| stochastic__cdisp | refused |  | skeb_main_alg_mod.x90 |  |
| stochastic__psif_hat | refused |  | skeb_main_alg_mod.x90 |  |
| stochastic__du_rot_skeb | refused |  | skeb_main_alg_mod.x90 |  |
| stochastic__dv_rot_skeb | refused |  | skeb_main_alg_mod.x90 |  |
| stochastic__du_div_skeb | refused |  | skeb_main_alg_mod.x90 |  |
| stochastic__dv_div_skeb | refused |  | skeb_main_alg_mod.x90 |  |
| stochastic__du_tot_skeb | refused |  | skeb_main_alg_mod.x90 |  |
| stochastic__dv_tot_skeb | refused |  | skeb_main_alg_mod.x90 |  |
| stochastic__dtheta_base_blpert | refused |  | blpert_main_alg_mod.x90 |  |
| stochastic__dmv_base_blpert | refused |  | blpert_main_alg_mod.x90 |  |

### surface

| id | port | note | sent by | suite files |
|---|---|---|---|---|
| surface__tile_fraction | written | jules_exp | jules_exp_diags_mod.f90 | gal_clim, gal_clim_chem, ls_and_jedi, name, ral, ral_ls_and_jedi, var_ops |
| surface__sea_ice_tile | refused |  | jules_seaice_diags_mod.x90 |  |
| surface__sea_tile | from XML | of surface__tile_fraction | the XML |  |
| surface__sea_ice_fraction | refused | XML, of surface__sea_ice_tile, surface__tile_fraction; not written: surface__sea_ice_tile | the XML | gal_clim, gal_clim_chem, ls_and_jedi, oper_nwp_gl, ral_ls_and_jedi, var_ops, ver |
| surface__urban_tile | from XML | of surface__tile_fraction | the XML | var_ops |
| surface__land_ice_tile | from XML | of surface__tile_fraction | the XML | var_ops |
| surface__land_fraction | refused | XML, of surface__sea_ice_tile, surface__tile_fraction; not written: surface__sea_ice_tile | the XML | gal_clim, gal_clim_chem, ls_and_jedi, oper_nwp_gl, ral, ral_ls_and_jedi, var_ops, ver |
| surface__z0m | written | jules_exp | jules_exp_diags_mod.f90 | gal_nwp, idealised, idealised1, name, oper_nwp_gl |
| surface__z0m_tile | written | jules_exp | jules_exp_diags_mod.f90 |  |
| surface__z0m_sea | from XML | of surface__z0m_tile | the XML | oper_nwp_gl |
| surface__z0m_eff | written | jules_exp | jules_exp_diags_mod.f90 |  |
| surface__z0h_eff | refused |  | jules_exp_diags_mod.f90 |  |
| surface__canopy_height | written | jules_exp | jules_exp_diags_mod.f90 | name, oper_nwp_gl |
| surface__leaf_area_index | written | jules_exp | jules_exp_diags_mod.f90 | oper_nwp_gl |
| surface__u10m | written | bl_imp | bl_imp_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, ls_and_jedi, oper_nwp_gl, ral, ral_ls_and_jedi, var_ops, ver |
| surface__v10m | written | bl_imp | bl_imp_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, ls_and_jedi, oper_nwp_gl, ral, ral_ls_and_jedi, var_ops, ver |
| surface__wspd10m | written | bl_imp | bl_imp_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, oper_nwp_gl, ral, ver |
| surface__u10m_neut | refused |  | bl_imp_diags_mod.x90 | gal_clim, gal_clim_chem, oper_nwp_gl |
| surface__v10m_neut | refused |  | bl_imp_diags_mod.x90 | gal_clim, gal_clim_chem, oper_nwp_gl |
| surface__wspd10m_neut | refused |  | bl_imp_diags_mod.x90 | gal_clim, gal_clim_chem |
| surface__wind_gust | written | bl_extra | bl_extra_diags_mod.x90, jules_imp_diags_mod.x90 | oper_nwp_gl |
| surface__scale_dep_wind_gust | written | bl_extra | bl_extra_diags_mod.x90, jules_imp_diags_mod.x90 |  |
| surface__ustar_implicit | refused |  | bl_imp_diags_mod.x90, jules_imp_diags_mod.x90 |  |
| surface__ustar | written | jules_exp | jules_exp_diags_mod.f90 | ls_and_jedi, ral_ls_and_jedi, var_ops |
| surface__taux_ssi | refused |  | bl_imp_diags_mod.x90 |  |
| surface__tauy_ssi | refused |  | bl_imp_diags_mod.x90 |  |
| surface__pseudotaux | refused |  | bl_imp_diags_mod.x90 | name |
| surface__pseudotauy | refused |  | bl_imp_diags_mod.x90 | name |
| surface__tile_temperature | written | jules_imp_2 | jules_imp_diags_mod.x90 | gal_clim, gal_clim_chem, idealised, idealised1, oper_nwp_gl |
| surface__sea_temperature | from XML | of surface__tile_temperature | the XML |  |
| surface__grid_surface_temperature | refused |  | jules_imp_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, idealised, idealised1, ls_and_jedi, oper_nwp_gl, ral, ral_ls_and_jedi, var_ops, ver |
| surface__land_surface_temperature | refused |  | jules_imp_diags_mod.x90 | oper_nwp_gl |
| surface__sea_ice_surface_temperature | refused |  | jules_imp_diags_mod.x90 |  |
| surface__t1p5m_surft | refused |  | jules_imp_diags_mod.x90 |  |
| surface__t1p5m | written | jules_imp_1 | jules_imp_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, ls_and_jedi, name, oper_nwp_gl, ral, ral_ls_and_jedi, var_ops, ver |
| surface__t1p5m_ssi | written | jules_imp_1 | jules_imp_diags_mod.x90 | oper_nwp_gl |
| surface__t1p5m_land | written | jules_imp_1 | jules_imp_diags_mod.x90 | oper_nwp_gl |
| surface__t10m_ssi | refused |  | jules_exp_diags_mod.f90, jules_imp_diags_mod.x90 |  |
| surface__q1p5m_surft | refused |  | jules_imp_diags_mod.x90 |  |
| surface__q1p5m | written | jules_imp_1 | jules_imp_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, oper_nwp_gl, ver |
| surface__q1p5m_ssi | written | jules_imp_1 | jules_imp_diags_mod.x90 |  |
| surface__q10m_ssi | refused |  | jules_exp_diags_mod.f90, jules_imp_diags_mod.x90 |  |
| surface__q1p5m_land | written | jules_imp_1 | jules_imp_diags_mod.x90 |  |
| surface__qcl1p5m | written | jules_imp_1 | jules_imp_diags_mod.x90 |  |
| surface__qcl1p5m_ssi | written | jules_imp_1 | jules_imp_diags_mod.x90 |  |
| surface__qcl1p5m_land | written | jules_imp_1 | jules_imp_diags_mod.x90 |  |
| surface__qt1p5m | from XML | of surface__q1p5m, surface__qcl1p5m | the XML | oper_nwp_gl, ral_ls_and_jedi |
| surface__rh1p5m | refused |  | jules_imp_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, ls_and_jedi, oper_nwp_gl, ral, ral_ls_and_jedi, var_ops, ver |
| surface__rh1p5m_ssi | refused |  | jules_imp_diags_mod.x90 | oper_nwp_gl |
| surface__rh1p5m_land | refused |  | jules_imp_diags_mod.x90 | oper_nwp_gl |
| surface__dew_point | written | bl_extra | bl_extra_diags_mod.x90, jules_imp_diags_mod.x90 | oper_nwp_gl, ral |
| surface__dew_point_ssi | written | bl_extra | bl_extra_diags_mod.x90, jules_imp_diags_mod.x90 | oper_nwp_gl |
| surface__dew_point_land | written | bl_extra | bl_extra_diags_mod.x90, jules_imp_diags_mod.x90 | oper_nwp_gl |
| surface__fog_fraction | written | bl_extra | bl_extra_diags_mod.x90, jules_imp_diags_mod.x90 | oper_nwp_gl, ral, ver |
| surface__fog_fraction_ssi | written | bl_extra | bl_extra_diags_mod.x90, jules_imp_diags_mod.x90 | oper_nwp_gl |
| surface__fog_fraction_land | written | bl_extra | bl_extra_diags_mod.x90, jules_imp_diags_mod.x90 | oper_nwp_gl |
| surface__vis_prob_5km | written | bl_extra | bl_extra_diags_mod.x90, jules_imp_diags_mod.x90 | oper_nwp_gl |
| surface__visibility_no_precip | written | bl_extra | bl_extra_diags_mod.x90, jules_imp_diags_mod.x90 | ls_and_jedi, ral_ls_and_jedi, var_ops, ver |
| surface__visibility_with_precip | written | bl_extra | bl_extra_diags_mod.x90, jules_imp_diags_mod.x90 | oper_nwp_gl, ral, ver |
| surface__visibility_with_precip_ssi | written | bl_extra | bl_extra_diags_mod.x90, jules_imp_diags_mod.x90 | oper_nwp_gl |
| surface__visibility_with_precip_land | written | bl_extra | bl_extra_diags_mod.x90, jules_imp_diags_mod.x90 | oper_nwp_gl |
| surface__visibility_with_dust | written | bl_extra | bl_extra_diags_mod.x90 | oper_nwp_gl |
| surface__visibility_with_precip_dust | written | bl_extra | bl_extra_diags_mod.x90 | oper_nwp_gl |
| surface__tile_heat_flux | written | jules_imp_2 | jules_imp_diags_mod.x90 | gal_clim, gal_clim_chem, idealised, idealised1 |
| surface__sea_tile_heat_flux | from XML | of surface__tile_heat_flux | the XML |  |
| surface__sea_mean_heat_flux | refused | XML, of surface__tile_heat_flux, surface__sea_ice_tile, surface__tile_fraction; not written: surface__sea_ice_tile | the XML | oper_nwp_gl |
| surface__land_mean_heat_flux | refused |  | jules_imp_diags_mod.x90 | oper_nwp_gl |
| surface__ssi_mean_heat_flux | refused |  | jules_imp_diags_mod.x90 | oper_nwp_gl |
| surface__tile_moisture_flux | written | jules_imp_2 | jules_imp_diags_mod.x90 | gal_clim, gal_clim_chem |
| surface__sea_tile_moisture_flux | from XML | of surface__tile_moisture_flux | the XML |  |
| surface__sea_mean_moisture_flux | refused | XML, of surface__tile_moisture_flux, surface__sea_ice_tile, surface__tile_fraction; not written: surface__sea_ice_tile | the XML | oper_nwp_gl |
| surface__latent_heat | written | jules_imp_2 | jules_imp_diags_mod.x90 |  |
| surface__grid_latent_heat | refused |  | jules_imp_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, idealised, idealised1, oper_nwp_gl, ral |
| surface__land_mean_latent_heat | refused |  | jules_imp_diags_mod.x90 | oper_nwp_gl |
| surface__ssi_mean_latent_heat | refused |  | jules_imp_diags_mod.x90 | oper_nwp_gl |
| surface__canopy_water | written | jules_extra | jules_soil_diags_mod.x90 | oper_nwp_gl |
| surface__grid_canopy_water | refused |  | jules_soil_diags_mod.x90 | gal_nwp, name, oper_nwp_gl |
| surface__throughfall | refused |  | jules_soil_diags_mod.x90 |  |
| surface__grid_throughfall | refused |  | jules_soil_diags_mod.x90 | gal_clim, gal_clim_chem |
| surface__canopy_evap | written | jules_imp_2 | jules_imp_diags_mod.x90 |  |
| surface__lake_evap | written | lake | lake_water_correction_alg_mod.x90 |  |
| surface__grid_canopy_evap | refused |  | jules_imp_diags_mod.x90 | gal_clim, gal_clim_chem |
| surface__soil_evap | refused |  | jules_imp_diags_mod.x90 | gal_clim, gal_clim_chem |
| surface__snowice_sublimation | written | jules_imp_2 | jules_imp_diags_mod.x90 | gal_clim, gal_clim_chem |
| surface__grid_sublimation | refused |  | jules_imp_diags_mod.x90 | gal_clim, gal_clim_chem, oper_nwp_gl |
| surface__snomlt_surf_htf | refused |  | jules_imp_diags_mod.x90 | gal_clim, gal_clim_chem |
| surface__surf_ht_flux | written | jules_imp_2 | jules_imp_diags_mod.x90 |  |
| surface__soil_surf_ht_flux | refused |  | jules_imp_diags_mod.x90 | oper_nwp_gl |
| surface__surf_sw_net | refused |  | jules_imp_diags_mod.x90 |  |
| surface__sea_tile_sw_net | refused | XML, of surface__surf_sw_net; not written: surface__surf_sw_net | the XML |  |
| surface__sea_mean_sw_net | refused | XML, of surface__surf_sw_net, surface__sea_ice_tile, surface__tile_fraction; not written: surface__surf_sw_net, surface__sea_ice_tile | the XML |  |
| surface__surf_radnet | refused |  | jules_imp_diags_mod.x90 |  |
| surface__surf_lw_up | refused |  | jules_imp_diags_mod.x90 |  |
| surface__surf_lw_down | refused |  | jules_imp_diags_mod.x90 |  |
| surface__sea_lw_up | refused | XML, of surface__surf_lw_up; not written: surface__surf_lw_up | the XML |  |
| surface__sea_lw_down | refused | XML, of surface__surf_lw_down; not written: surface__surf_lw_down | the XML |  |
| surface__sea_tile_lw_net | refused | XML, of surface__surf_lw_down, surface__surf_lw_up; not written: surface__surf_lw_down, surface__surf_lw_up | the XML |  |
| surface__sea_mean_lw_net | refused | XML, of surface__surf_lw_down, surface__surf_lw_up, surface__sea_ice_tile, surface__tile_fraction; not written: surface__surf_lw_down, surface__surf_lw_up, surface__sea_ice_tile | the XML | oper_nwp_gl |
| surface__gross_prim_prod | refused |  | jules_exp_diags_mod.f90 | gal_clim, gal_clim_chem |
| surface__net_prim_prod | written | jules_exp | jules_exp_diags_mod.f90 | gal_clim, gal_clim_chem |
| surface__gc_tile | written | jules_exp | jules_exp_diags_mod.f90 | name, oper_nwp_gl |
| surface__soil_respiration | refused |  | jules_exp_diags_mod.f90 |  |
| surface__wrr | refused |  | no sender |  |
| surface__hwr | refused |  | no sender |  |
| surface__hgt | refused |  | no sender |  |
| surface__ztm | refused |  | no sender |  |
| surface__disp | refused |  | no sender |  |
| surface__albwl | refused |  | no sender |  |
| surface__albrd | refused |  | no sender |  |
| surface__grid_sensible_heat | from XML | of turbulence__heat_flux_bl | the XML | gal_clim, gal_clim_chem, gal_nwp, oper_nwp_gl, ral |
| surface__grid_moisture_flux | from XML | of turbulence__moist_flux_bl | the XML | gal_clim, gal_clim_chem, gal_nwp, oper_nwp_gl |
| surface__surface_taux | refused | XML, of turbulence__taux; not written: turbulence__taux | the XML | gal_clim, gal_clim_chem, gal_nwp, oper_nwp_gl |
| surface__surface_tauy | refused | XML, of turbulence__tauy; not written: turbulence__tauy | the XML | gal_clim, gal_clim_chem, gal_nwp, oper_nwp_gl |

### turbulence

| id | port | note | sent by | suite files |
|---|---|---|---|---|
| turbulence__dtheta_bl | written | bl_imp | bl_imp_diags_mod.x90 |  |
| turbulence__dt_bl | refused |  | bl_imp_diags_mod.x90 |  |
| turbulence__dmv_bl | refused |  | bl_imp_diags_mod.x90 |  |
| turbulence__dmcl_bl | refused |  | bl_imp_diags_mod.x90 |  |
| turbulence__dms_bl | refused |  | bl_imp_diags_mod.x90 |  |
| turbulence__dbcf_bl | refused |  | bl_imp_diags_mod.x90, cld_incs_mod.x90 |  |
| turbulence__dacf_bl | refused |  | bl_imp_diags_mod.x90 |  |
| turbulence__dcfl_bl | refused |  | bl_imp_diags_mod.x90, cld_incs_mod.x90 |  |
| turbulence__dcff_bl | refused |  | bl_imp_diags_mod.x90, cld_incs_mod.x90 |  |
| turbulence__du_bl | refused |  | bl_imp_diags_mod.x90 |  |
| turbulence__dv_bl | refused |  | bl_imp_diags_mod.x90 |  |
| turbulence__dw_bl | refused |  | bl_imp_diags_mod.x90 |  |
| turbulence__zh | written | bl_imp | bl_imp_diags_mod.x90 | gal_clim, gal_clim_chem, gal_nwp, idealised, idealised1, ls_and_jedi, name, oper_nwp_gl, ral, var_ops |
| turbulence__zht | refused |  | bl_exp_diags_mod.f90 | gal_nwp, ral, var_ops |
| turbulence__zhsc | written | bl_exp | bl_exp_diags_mod.f90 |  |
| turbulence__oblen | refused |  | bl_exp_diags_mod.f90 | ls_and_jedi, ral_ls_and_jedi, var_ops |
| turbulence__bl_weight_1dbl | written | bl_exp | bl_exp_diags_mod.f90 |  |
| turbulence__wvar | written | bl_exp | bl_exp_diags_mod.f90 |  |
| turbulence__thermal_speed | written | bl_extra | bl_extra_diags_mod.x90, jules_imp_diags_mod.x90 | oper_nwp_gl |
| turbulence__dsldzm | written | bl_exp | bl_exp_diags_mod.f90 |  |
| turbulence__mix_len_bm | written | bl_exp | bl_exp_diags_mod.f90 |  |
| turbulence__gradrinr | written | bl_exp | bl_exp_diags_mod.f90, bl_hoc_exp_diags_mod.f90 |  |
| turbulence__rib | from XML | of turbulence__gradrinr | the XML | gal_nwp, oper_nwp_gl |
| turbulence__rhokh | written | bl_exp | bl_exp_diags_mod.f90, bl_hoc_exp_diags_mod.f90 |  |
| turbulence__rhokm | refused |  | bl_hoc_exp_diags_mod.f90 |  |
| turbulence__heat_flux_bl | written | bl_imp | bl_imp_diags_mod.x90 | name, ral |
| turbulence__moist_flux_bl | written | bl_imp | bl_imp_diags_mod.x90 |  |
| turbulence__taux | refused |  | bl_imp_diags_mod.x90 |  |
| turbulence__tauy | refused |  | bl_imp_diags_mod.x90 |  |
| turbulence__rdz_tq | written | bl_exp | bl_exp_diags_mod.f90, bl_hoc_exp_diags_mod.f90 |  |
| turbulence__dtrdz_tq | written | bl_exp | bl_exp_diags_mod.f90, bl_hoc_exp_diags_mod.f90 |  |
| turbulence__ent_we_lim | written | bl_exp | bl_exp_diags_mod.f90 |  |
| turbulence__ent_we_lim_dsc | written | bl_exp | bl_exp_diags_mod.f90 |  |
| turbulence__ent_t_frac | written | bl_exp | bl_exp_diags_mod.f90 |  |
| turbulence__ent_t_frac_dsc | written | bl_exp | bl_exp_diags_mod.f90 |  |
| turbulence__ent_zrzi | written | bl_exp | bl_exp_diags_mod.f90 |  |
| turbulence__ent_zrzi_dsc | written | bl_exp | bl_exp_diags_mod.f90 |  |
| turbulence__tke | written | bl_exp | bl_exp_diags_mod.f90, bl_hoc_exp_diags_mod.f90 |  |
| turbulence__tsq | refused |  | bl_hoc_exp_diags_mod.f90 |  |
| turbulence__qsq | refused |  | bl_hoc_exp_diags_mod.f90 |  |
| turbulence__cov | refused |  | bl_hoc_exp_diags_mod.f90 |  |
| turbulence__zhpar_shcu | refused |  | no sender |  |
| turbulence__master_length | refused |  | bl_hoc_exp_diags_mod.f90 |  |
| turbulence__rhogamu | refused |  | bl_hoc_exp_diags_mod.f90 |  |
| turbulence__rhogamv | refused |  | bl_hoc_exp_diags_mod.f90 |  |
| turbulence__rhogamt | refused |  | bl_hoc_exp_diags_mod.f90 |  |
| turbulence__rhogamq | refused |  | bl_hoc_exp_diags_mod.f90 |  |
| turbulence__tke_shr_prod | refused |  | bl_hoc_exp_diags_mod.f90 |  |
| turbulence__tke_boy_prod | refused |  | bl_hoc_exp_diags_mod.f90 |  |
| turbulence__tke_dissp | refused |  | bl_hoc_exp_diags_mod.f90 |  |
| turbulence__sm25 | refused |  | bl_hoc_exp_diags_mod.f90 |  |
| turbulence__sh25 | refused |  | bl_hoc_exp_diags_mod.f90 |  |
| turbulence__dbdz | refused |  | bl_hoc_exp_diags_mod.f90 |  |
| turbulence__dvdzm | refused |  | bl_hoc_exp_diags_mod.f90 |  |
| turbulence__cumulus | written | bl_exp | bl_exp_diags_mod.f90, bl_hoc_exp_diags_mod.f90 | gal_clim, gal_clim_chem, gal_nwp |
| turbulence__bl_type_ind | written | bl_exp | bl_exp_diags_mod.f90, bl_hoc_exp_diags_mod.f90 | gal_clim, gal_clim_chem, gal_nwp, ral |
| turbulence__ntml | written | bl_exp | bl_exp_diags_mod.f90, bl_hoc_exp_diags_mod.f90 | var_ops |
| turbulence__level_ent | written | bl_exp | bl_exp_diags_mod.f90 |  |
| turbulence__level_ent_dsc | written | bl_exp | bl_exp_diags_mod.f90 |  |

### zoomed

| id | port | note | sent by | suite files |
|---|---|---|---|---|
| zoomed__orography | from XML | of height_wth | the XML |  |
| zoomed__sea_tile | from XML | of surface__tile_fraction | the XML |  |
| zoomed__urban_tile | from XML | of surface__tile_fraction | the XML |  |
| zoomed__land_ice_tile | from XML | of surface__tile_fraction | the XML |  |
| zoomed__z0m_sea | from XML | of surface__z0m_tile | the XML |  |
| zoomed__sea_temperature | from XML | of surface__tile_temperature | the XML |  |
| zoomed__sea_heat_flux | from XML | of surface__tile_heat_flux | the XML |  |
| zoomed__sea_moisture_flux | from XML | of surface__tile_moisture_flux | the XML |  |
| zoomed__sea_sw_net | refused | XML, of surface__surf_sw_net; not written: surface__surf_sw_net | the XML |  |
| zoomed__sea_lw_up | refused | XML, of surface__surf_lw_up; not written: surface__surf_lw_up | the XML |  |
| zoomed__sea_lw_down | refused | XML, of surface__surf_lw_down; not written: surface__surf_lw_down | the XML |  |
| zoomed__sh | from XML | of turbulence__heat_flux_bl | the XML |  |
| zoomed__evap | from XML | of turbulence__moist_flux_bl | the XML |  |
| zoomed__taux | refused | XML, of turbulence__taux; not written: turbulence__taux | the XML |  |
| zoomed__tauy | refused | XML, of turbulence__tauy; not written: turbulence__tauy | the XML |  |
| zoomed__snowpack_density_C3grass | from XML | of snow__snowpack_density | the XML |  |
| zoomed__soil_moisture_top_layer | from XML | of soil__soil_moisture | the XML |  |
| zoomed__rib | from XML | of turbulence__gradrinr | the XML |  |
| zoomed__pstar | from XML | of processed__pressure_in_wth | the XML |  |
