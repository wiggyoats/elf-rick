// aerosol_ukca_kernel_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "interfaces/physics_schemes_interface/ukca/gen/aerosol_ukca_kernel_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "interfaces/physics_schemes_interface/ukca/modules/constants_mod.hpp"
#include "science/physics_schemes/um/modules/conversions_mod.hpp"
#include "interfaces/jules_interface/modules/jules_control_init_mod.hpp"
#include "interfaces/physics_schemes_interface/ukca/modules/um_ukca_init_mod.hpp"
#include "interfaces/physics_schemes_interface/ukca/modules/chemistry_config_mod.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "jules/modules/jules_surface_types_mod.hpp"
#include "jules/modules/jules_surface_mod.hpp"
#include "jules/modules/jules_sea_seaice_mod.hpp"
#include "jules/modules/jules_urban_mod.hpp"
#include "interfaces/physics_schemes_interface/ukca/modules/ancil_info.hpp"
#include "jules/modules/theta_field_sizes_mod.hpp"
#include "ukca/modules/ukca_diagnostics_type_mod.hpp"
#include "interfaces/physics_schemes_interface/ukca/gen/atmos_ukca_humidity_mod.hpp"
#include "interfaces/physics_schemes_interface/ukca/gen/ancil_info.hpp"
#include "interfaces/physics_schemes_interface/ukca/gen/urban_param_mod.hpp"
#include "interfaces/physics_schemes_interface/ukca/gen/tilepts_jls.hpp"
#include "interfaces/physics_schemes_interface/ukca/gen/sparm_jls_mod.hpp"
#include "ukca/gen/ukca_step_control_mod.hpp"
#include "science/physics_schemes/um/modules/timestep_mod.hpp"

namespace lfric::physics::uk {

// aerosol_ukca_code (aerosol_ukca_kernel_mod.f90 lines 666-5846)
void aerosol_ukca_code(int nlayers, int seg_len, double* o3p_p, double* o1d_p, double* o3_p, double* n_p, double* no_p, double* no3_p, double* lumped_n_p, double* no2_p, double* n2o5_p, double* ho2no2_p, double* hono2_p, double* h2o2_p, double* ch4_p, double* co_p, double* hcho_p, double* meoo_p, double* meooh_p, double* h_p, double* oh_p, double* ho2_p, double* cl_p, double* cl2o2_p, double* clo_p, double* oclo_p, double* br_p, double* lumped_br_p, double* bro_p, double* brcl_p, double* brono2_p, double* n2o_p, double* lumped_cl_p, double* hcl_p, double* hocl_p, double* hbr_p, double* hobr_p, double* clono2_p, double* cfcl3_p, double* cf2cl2_p, double* mebr_p, double* hono_p, double* c2h6_p, double* etoo_p, double* etooh_p, double* mecho_p, double* meco3_p, double* pan_p, double* c3h8_p, double* n_proo_p, double* i_proo_p, double* n_prooh_p, double* i_prooh_p, double* etcho_p, double* etco3_p, double* me2co_p, double* mecoch2oo_p, double* mecoch2ooh_p, double* ppan_p, double* meono2_p, double* c5h8_p, double* iso2_p, double* isooh_p, double* ison_p, double* macr_p, double* macro2_p, double* macrooh_p, double* mpan_p, double* hacet_p, double* mgly_p, double* nald_p, double* hcooh_p, double* meco3h_p, double* meco2h_p, double* h2_p, double* meoh_p, double* msa_p, double* nh3_p, double* cs2_p, double* csul_p, double* h2s_p, double* so3_p, double* passive_o3_p, double* age_of_air_p, double* dms_p, double* so2_p, double* h2so4_p, double* dmso_p, double* monoterpene_p, double* secondary_organic_p, double* n_nuc_sol_p, double* nuc_sol_su_p, double* nuc_sol_om_p, double* n_ait_sol_p, double* ait_sol_su_p, double* ait_sol_bc_p, double* ait_sol_om_p, double* n_acc_sol_p, double* acc_sol_su_p, double* acc_sol_bc_p, double* acc_sol_om_p, double* acc_sol_ss_p, double* n_cor_sol_p, double* cor_sol_su_p, double* cor_sol_bc_p, double* cor_sol_om_p, double* cor_sol_ss_p, double* n_ait_ins_p, double* ait_ins_bc_p, double* ait_ins_om_p, double* n_acc_ins_p, double* acc_ins_du_p, double* n_cor_ins_p, double* cor_ins_du_p, double* cloud_drop_no_conc_p, double* drydp_ait_sol_p, double* drydp_acc_sol_p, double* drydp_cor_sol_p, double* drydp_ait_ins_p, double* drydp_acc_ins_p, double* drydp_cor_ins_p, double* wetdp_ait_sol_p, double* wetdp_acc_sol_p, double* wetdp_cor_sol_p, double* rhopar_ait_sol_p, double* rhopar_acc_sol_p, double* rhopar_cor_sol_p, double* rhopar_ait_ins_p, double* rhopar_acc_ins_p, double* rhopar_cor_ins_p, double* pvol_wat_ait_sol_p, double* pvol_wat_acc_sol_p, double* pvol_wat_cor_sol_p, double* pvol_su_ait_sol_p, double* pvol_bc_ait_sol_p, double* pvol_om_ait_sol_p, double* pvol_su_acc_sol_p, double* pvol_bc_acc_sol_p, double* pvol_om_acc_sol_p, double* pvol_ss_acc_sol_p, double* pvol_su_cor_sol_p, double* pvol_bc_cor_sol_p, double* pvol_om_cor_sol_p, double* pvol_ss_cor_sol_p, double* pvol_bc_ait_ins_p, double* pvol_om_ait_ins_p, double* pvol_du_acc_ins_p, double* pvol_du_cor_ins_p, double* diagnostics_fullht_real_p, int n_req_ukca_diags_3d, int timestep_number, int current_time_year, int current_time_month, int current_time_day, int current_time_hour, int current_time_minute, int current_time_second, int current_time_daynum, int previous_time_year, int previous_time_month, int previous_time_day, int previous_time_hour, int previous_time_minute, int previous_time_second, int previous_time_daynum, double atmospheric_ccl4, double atmospheric_cfc113, double atmospheric_cfc114, double atmospheric_cfc115, double atmospheric_cfc11, double atmospheric_cfc12, double atmospheric_ch2br2, double atmospheric_chbr3, double atmospheric_ch4, double atmospheric_co2, double atmospheric_csul, double atmospheric_h1202, double atmospheric_h1211, double atmospheric_h1301, double atmospheric_h2, double atmospheric_h2402, double atmospheric_hfc125, double atmospheric_hfc134a, double atmospheric_hcfc141b, double atmospheric_hcfc142b, double atmospheric_hcfc22, double atmospheric_mebr, double atmospheric_meccl3, double atmospheric_mecl, double atmospheric_n2, double atmospheric_n2o, double atmospheric_o2, double* theta_wth_p, double* exner_in_w3_p, double* exner_in_wth_p, double* u3_in_wth_p, double* m_v_n_p, double* m_cl_n_p, double* m_cf_n_p, double* height_w3_p, double* wetrho_in_wth_p, double* detj_shifted_p, double* height_wth_p, double* ls_rain_3d_p, double* ls_snow_3d_p, double* autoconv_p, double* accretion_p, double* rim_cry_p, double* rim_agg_p, double* tke_bl_p, double* conv_rain_3d_p, double* conv_snow_3d_p, double* conv_cloud_amount_p, double* area_cloud_frac_p, double* cf_bulk_p, double* cf_liq_p, double* tile_fraction_p, double* tile_temperature_p, double* tile_heat_flux_p, double* gc_tile_p, double* leaf_area_index_p, double* canopy_height_p, double* soil_moisture_p, double* latitude_p, double* longitude_p, double* grid_surf_area_p, double* sin_stellar_declination_rts_p, double* stellar_eqn_of_time_rts_p, double* soil_roughness_p, double* z0m_p, double* urbztm_p, double* ustar_p, double* wspd10m_p, double* chloro_sea_p, double* zh_p, double* wetrho_in_w3_p, double* rhokh_bl_p, double* rdz_tq_bl_p, double* dtrdz_tq_bl_p, double* zhsc_p, double* conv_cloud_lwp_p, double* surf_albedo_p, double* conv_cloud_base_p, double* conv_cloud_top_p, int* level_ent_p, int* level_ent_dsc_p, double* ent_we_lim_p, double* ent_t_frac_p, double* ent_zrzi_p, double* ent_we_lim_dsc_p, double* ent_t_frac_dsc_p, double* ent_zrzi_dsc_p, double* h2o2_limit_p, double* dms_conc_ocean_p, double* dust_flux_p, double* surf_wetness_p, double* emiss_c2h6_p, double* emiss_c3h8_p, double* emiss_c5h8_p, double* emiss_ch4_p, double* emiss_co_p, double* emiss_hcho_p, double* emiss_me2co_p, double* emiss_mecho_p, double* emiss_meoh_p, double* emiss_nh3_p, double* emiss_no_p, double* emiss_bc_biofuel_p, double* emiss_bc_biomass_high_p, double* emiss_bc_biomass_low_p, double* emiss_bc_fossil_p, double* emiss_dms_land_p, double* emiss_monoterp_p, double* emiss_om_biofuel_p, double* emiss_om_biomass_high_p, double* emiss_om_biomass_low_p, double* emiss_om_fossil_p, double* emiss_so2_high_p, double* emiss_so2_low_p, double* emiss_no_aircrft_p, double* emiss_bc_biomass_p, double* emiss_om_biomass_p, double* emiss_so2_nat_p, double* photol_rates_p, int ndf_wth, int undf_wth, int* map_wth_p, int ndf_wdiag, int undf_wdiag, int* map_wdiag_p, int ndf_w3, int undf_w3, int* map_w3_p, int ndf_tile, int undf_tile, int* map_tile_p, int ndf_pft, int undf_pft, int* map_pft_p, int ndf_soil, int undf_soil, int* map_soil_p, int ndf_2d, int undf_2d, int* map_2d_p, int ndf_ent, int undf_ent, int* map_ent_p, int ndf_dust, int undf_dust, int* map_dust_p, int ndf_nphot, int undf_nphot, int* map_nphot_p) {
  using timestep_mod::timestep;
  using constants_mod::radians_to_degrees;
  using conversions_mod::rsec_per_day;
  using conversions_mod::rsec_per_hour;
  using jules_control_init_mod::n_surf_tile;
  using jules_control_init_mod::n_land_tile;
  using jules_control_init_mod::n_sea_ice_tile;
  using jules_control_init_mod::first_sea_ice_tile;
  using um_ukca_init_mod::tracer_names;
  using um_ukca_init_mod::ntp_names;
  using um_ukca_init_mod::env_names_scalar_real;
  using um_ukca_init_mod::env_names_flat_integer;
  using um_ukca_init_mod::env_names_flat_real;
  using um_ukca_init_mod::env_names_flat_logical;
  using um_ukca_init_mod::env_names_flatpft_real;
  using um_ukca_init_mod::env_names_fullht_real;
  using um_ukca_init_mod::env_names_fullht0_real;
  using um_ukca_init_mod::env_names_fullhtp1_real;
  using um_ukca_init_mod::env_names_bllev_real;
  using um_ukca_init_mod::env_names_entlev_real;
  using um_ukca_init_mod::env_names_land_real;
  using um_ukca_init_mod::env_names_landtile_real;
  using um_ukca_init_mod::env_names_landtile_logical;
  using um_ukca_init_mod::env_names_landpft_real;
  using um_ukca_init_mod::emiss_names_flat;
  using um_ukca_init_mod::emiss_names_fullht;
  using um_ukca_init_mod::fldname_o3p;
  using um_ukca_init_mod::fldname_o3;
  using um_ukca_init_mod::fldname_n;
  using um_ukca_init_mod::fldname_no;
  using um_ukca_init_mod::fldname_no3;
  using um_ukca_init_mod::fldname_lumped_n;
  using um_ukca_init_mod::fldname_n2o5;
  using um_ukca_init_mod::fldname_ho2no2;
  using um_ukca_init_mod::fldname_hono2;
  using um_ukca_init_mod::fldname_ch4;
  using um_ukca_init_mod::fldname_co;
  using um_ukca_init_mod::fldname_hcho;
  using um_ukca_init_mod::fldname_meooh;
  using um_ukca_init_mod::fldname_h;
  using um_ukca_init_mod::fldname_ch2o;
  using um_ukca_init_mod::fldname_oh;
  using um_ukca_init_mod::fldname_ho2;
  using um_ukca_init_mod::fldname_cl;
  using um_ukca_init_mod::fldname_cl2o2;
  using um_ukca_init_mod::fldname_clo;
  using um_ukca_init_mod::fldname_oclo;
  using um_ukca_init_mod::fldname_br;
  using um_ukca_init_mod::fldname_lumped_br;
  using um_ukca_init_mod::fldname_brcl;
  using um_ukca_init_mod::fldname_brono2;
  using um_ukca_init_mod::fldname_n2o;
  using um_ukca_init_mod::fldname_lumped_cl;
  using um_ukca_init_mod::fldname_hocl;
  using um_ukca_init_mod::fldname_hbr;
  using um_ukca_init_mod::fldname_hobr;
  using um_ukca_init_mod::fldname_clono2;
  using um_ukca_init_mod::fldname_cfcl3;
  using um_ukca_init_mod::fldname_cf2cl2;
  using um_ukca_init_mod::fldname_mebr;
  using um_ukca_init_mod::fldname_hono;
  using um_ukca_init_mod::fldname_c2h6;
  using um_ukca_init_mod::fldname_etooh;
  using um_ukca_init_mod::fldname_mecho;
  using um_ukca_init_mod::fldname_pan;
  using um_ukca_init_mod::fldname_c3h8;
  using um_ukca_init_mod::fldname_n_prooh;
  using um_ukca_init_mod::fldname_i_prooh;
  using um_ukca_init_mod::fldname_etcho;
  using um_ukca_init_mod::fldname_me2co;
  using um_ukca_init_mod::fldname_mecoch2ooh;
  using um_ukca_init_mod::fldname_ppan;
  using um_ukca_init_mod::fldname_meono2;
  using um_ukca_init_mod::fldname_c5h8;
  using um_ukca_init_mod::fldname_isooh;
  using um_ukca_init_mod::fldname_ison;
  using um_ukca_init_mod::fldname_macr;
  using um_ukca_init_mod::fldname_macrooh;
  using um_ukca_init_mod::fldname_mpan;
  using um_ukca_init_mod::fldname_hacet;
  using um_ukca_init_mod::fldname_mgly;
  using um_ukca_init_mod::fldname_nald;
  using um_ukca_init_mod::fldname_hcooh;
  using um_ukca_init_mod::fldname_meco3h;
  using um_ukca_init_mod::fldname_meco2h;
  using um_ukca_init_mod::fldname_h2;
  using um_ukca_init_mod::fldname_meoh;
  using um_ukca_init_mod::fldname_msa;
  using um_ukca_init_mod::fldname_nh3;
  using um_ukca_init_mod::fldname_cs2;
  using um_ukca_init_mod::fldname_csul;
  using um_ukca_init_mod::fldname_h2s;
  using um_ukca_init_mod::fldname_so3;
  using um_ukca_init_mod::fldname_passive_o3;
  using um_ukca_init_mod::fldname_age_of_air;
  using um_ukca_init_mod::fldname_no2;
  using um_ukca_init_mod::fldname_hcl;
  using um_ukca_init_mod::fldname_bro;
  using um_ukca_init_mod::fldname_o1d;
  using um_ukca_init_mod::fldname_meoo;
  using um_ukca_init_mod::fldname_meco3;
  using um_ukca_init_mod::fldname_etoo;
  using um_ukca_init_mod::fldname_iso2;
  using um_ukca_init_mod::fldname_n_proo;
  using um_ukca_init_mod::fldname_i_proo;
  using um_ukca_init_mod::fldname_etco3;
  using um_ukca_init_mod::fldname_mecoch2oo;
  using um_ukca_init_mod::fldname_macro2;
  using um_ukca_init_mod::fldname_h2o2;
  using um_ukca_init_mod::fldname_dms;
  using um_ukca_init_mod::fldname_so2;
  using um_ukca_init_mod::fldname_h2so4;
  using um_ukca_init_mod::fldname_dmso;
  using um_ukca_init_mod::fldname_monoterpene;
  using um_ukca_init_mod::fldname_secondary_organic;
  using um_ukca_init_mod::fldname_n_nuc_sol;
  using um_ukca_init_mod::fldname_nuc_sol_su;
  using um_ukca_init_mod::fldname_nuc_sol_om;
  using um_ukca_init_mod::fldname_n_ait_sol;
  using um_ukca_init_mod::fldname_ait_sol_su;
  using um_ukca_init_mod::fldname_ait_sol_bc;
  using um_ukca_init_mod::fldname_ait_sol_om;
  using um_ukca_init_mod::fldname_n_acc_sol;
  using um_ukca_init_mod::fldname_acc_sol_su;
  using um_ukca_init_mod::fldname_acc_sol_bc;
  using um_ukca_init_mod::fldname_acc_sol_om;
  using um_ukca_init_mod::fldname_acc_sol_ss;
  using um_ukca_init_mod::fldname_acc_sol_du;
  using um_ukca_init_mod::fldname_n_cor_sol;
  using um_ukca_init_mod::fldname_cor_sol_su;
  using um_ukca_init_mod::fldname_cor_sol_bc;
  using um_ukca_init_mod::fldname_cor_sol_om;
  using um_ukca_init_mod::fldname_cor_sol_ss;
  using um_ukca_init_mod::fldname_cor_sol_du;
  using um_ukca_init_mod::fldname_n_ait_ins;
  using um_ukca_init_mod::fldname_ait_ins_bc;
  using um_ukca_init_mod::fldname_ait_ins_om;
  using um_ukca_init_mod::fldname_n_acc_ins;
  using um_ukca_init_mod::fldname_acc_ins_du;
  using um_ukca_init_mod::fldname_n_cor_ins;
  using um_ukca_init_mod::fldname_cor_ins_du;
  using um_ukca_init_mod::fldname_cloud_drop_no_conc;
  using um_ukca_init_mod::fldname_surfarea;
  using um_ukca_init_mod::fldname_drydp_ait_sol;
  using um_ukca_init_mod::fldname_drydp_acc_sol;
  using um_ukca_init_mod::fldname_drydp_cor_sol;
  using um_ukca_init_mod::fldname_drydp_ait_ins;
  using um_ukca_init_mod::fldname_drydp_acc_ins;
  using um_ukca_init_mod::fldname_drydp_cor_ins;
  using um_ukca_init_mod::fldname_wetdp_ait_sol;
  using um_ukca_init_mod::fldname_wetdp_acc_sol;
  using um_ukca_init_mod::fldname_wetdp_cor_sol;
  using um_ukca_init_mod::fldname_rhopar_ait_sol;
  using um_ukca_init_mod::fldname_rhopar_acc_sol;
  using um_ukca_init_mod::fldname_rhopar_cor_sol;
  using um_ukca_init_mod::fldname_rhopar_ait_ins;
  using um_ukca_init_mod::fldname_rhopar_acc_ins;
  using um_ukca_init_mod::fldname_rhopar_cor_ins;
  using um_ukca_init_mod::fldname_pvol_su_ait_sol;
  using um_ukca_init_mod::fldname_pvol_bc_ait_sol;
  using um_ukca_init_mod::fldname_pvol_om_ait_sol;
  using um_ukca_init_mod::fldname_pvol_wat_ait_sol;
  using um_ukca_init_mod::fldname_pvol_su_acc_sol;
  using um_ukca_init_mod::fldname_pvol_bc_acc_sol;
  using um_ukca_init_mod::fldname_pvol_om_acc_sol;
  using um_ukca_init_mod::fldname_pvol_ss_acc_sol;
  using um_ukca_init_mod::fldname_pvol_du_acc_sol;
  using um_ukca_init_mod::fldname_pvol_wat_acc_sol;
  using um_ukca_init_mod::fldname_pvol_su_cor_sol;
  using um_ukca_init_mod::fldname_pvol_bc_cor_sol;
  using um_ukca_init_mod::fldname_pvol_om_cor_sol;
  using um_ukca_init_mod::fldname_pvol_ss_cor_sol;
  using um_ukca_init_mod::fldname_pvol_du_cor_sol;
  using um_ukca_init_mod::fldname_pvol_wat_cor_sol;
  using um_ukca_init_mod::fldname_pvol_bc_ait_ins;
  using um_ukca_init_mod::fldname_pvol_om_ait_ins;
  using um_ukca_init_mod::fldname_pvol_du_acc_ins;
  using um_ukca_init_mod::fldname_pvol_du_cor_ins;
  using um_ukca_init_mod::fldname_sin_declination;
  using um_ukca_init_mod::fldname_equation_of_time;
  using um_ukca_init_mod::fldname_kent;
  using um_ukca_init_mod::fldname_kent_dsc;
  using um_ukca_init_mod::fldname_latitude;
  using um_ukca_init_mod::fldname_longitude;
  using um_ukca_init_mod::fldname_sin_latitude;
  using um_ukca_init_mod::fldname_cos_latitude;
  using um_ukca_init_mod::fldname_tan_latitude;
  using um_ukca_init_mod::fldname_frac_seaice;
  using um_ukca_init_mod::fldname_tstar;
  using um_ukca_init_mod::fldname_pstar;
  using um_ukca_init_mod::fldname_rough_length;
  using um_ukca_init_mod::fldname_ustar;
  using um_ukca_init_mod::fldname_surf_hf;
  using um_ukca_init_mod::fldname_zbl;
  using um_ukca_init_mod::fldname_u_scalar_10m;
  using um_ukca_init_mod::fldname_chloro_sea;
  using um_ukca_init_mod::fldname_dms_sea_conc;
  using um_ukca_init_mod::fldname_dust_flux_div1;
  using um_ukca_init_mod::fldname_dust_flux_div2;
  using um_ukca_init_mod::fldname_dust_flux_div3;
  using um_ukca_init_mod::fldname_dust_flux_div4;
  using um_ukca_init_mod::fldname_dust_flux_div5;
  using um_ukca_init_mod::fldname_dust_flux_div6;
  using um_ukca_init_mod::fldname_zhsc;
  using um_ukca_init_mod::fldname_surf_wetness;
  using um_ukca_init_mod::fldname_l_land;
  using um_ukca_init_mod::fldname_stcon;
  using um_ukca_init_mod::fldname_theta;
  using um_ukca_init_mod::fldname_exner_theta_lev;
  using um_ukca_init_mod::fldname_p_theta_lev;
  using um_ukca_init_mod::fldname_p_rho_lev;
  using um_ukca_init_mod::fldname_q;
  using um_ukca_init_mod::fldname_qcl;
  using um_ukca_init_mod::fldname_qcf;
  using um_ukca_init_mod::fldname_bulk_cloud_frac;
  using um_ukca_init_mod::fldname_ls_rain3d;
  using um_ukca_init_mod::fldname_ls_snow3d;
  using um_ukca_init_mod::fldname_conv_rain3d;
  using um_ukca_init_mod::fldname_conv_snow3d;
  using um_ukca_init_mod::fldname_rho_r2;
  using um_ukca_init_mod::fldname_o3_offline;
  using um_ukca_init_mod::fldname_no3_offline;
  using um_ukca_init_mod::fldname_oh_offline;
  using um_ukca_init_mod::fldname_ho2_offline;
  using um_ukca_init_mod::fldname_h2o2_limit;
  using um_ukca_init_mod::fldname_rel_humid;
  using um_ukca_init_mod::fldname_rel_humid_clear_sky;
  using um_ukca_init_mod::fldname_svp;
  using um_ukca_init_mod::fldname_liq_cloud_frac;
  using um_ukca_init_mod::fldname_autoconv;
  using um_ukca_init_mod::fldname_accretion;
  using um_ukca_init_mod::fldname_rim_cry;
  using um_ukca_init_mod::fldname_rim_agg;
  using um_ukca_init_mod::fldname_vertvel;
  using um_ukca_init_mod::fldname_interf_z;
  using um_ukca_init_mod::fldname_exner_rho_lev;
  using um_ukca_init_mod::fldname_rhokh_rdz;
  using um_ukca_init_mod::fldname_dtrdz;
  using um_ukca_init_mod::fldname_bl_tke;
  using um_ukca_init_mod::fldname_we_lim;
  using um_ukca_init_mod::fldname_t_frac;
  using um_ukca_init_mod::fldname_zrzi;
  using um_ukca_init_mod::fldname_we_lim_dsc;
  using um_ukca_init_mod::fldname_t_frac_dsc;
  using um_ukca_init_mod::fldname_zrzi_dsc;
  using um_ukca_init_mod::fldname_frac_land;
  using um_ukca_init_mod::fldname_soil_moisture_layer1;
  using um_ukca_init_mod::fldname_frac_surft;
  using um_ukca_init_mod::fldname_tstar_surft;
  using um_ukca_init_mod::fldname_z0_surft;
  using um_ukca_init_mod::fldname_l_active_surft;
  using um_ukca_init_mod::fldname_lai_pft;
  using um_ukca_init_mod::fldname_canht_pft;
  using um_ukca_init_mod::fldname_atmos_ccl4;
  using um_ukca_init_mod::fldname_atmos_cfc113;
  using um_ukca_init_mod::fldname_atmos_cfc114;
  using um_ukca_init_mod::fldname_atmos_cfc115;
  using um_ukca_init_mod::fldname_atmos_cfc11;
  using um_ukca_init_mod::fldname_atmos_cfc12;
  using um_ukca_init_mod::fldname_atmos_ch2br2;
  using um_ukca_init_mod::fldname_atmos_chbr3;
  using um_ukca_init_mod::fldname_atmos_ch4;
  using um_ukca_init_mod::fldname_atmos_co2;
  using um_ukca_init_mod::fldname_atmos_csul;
  using um_ukca_init_mod::fldname_atmos_h1202;
  using um_ukca_init_mod::fldname_atmos_h1211;
  using um_ukca_init_mod::fldname_atmos_h1301;
  using um_ukca_init_mod::fldname_atmos_h2;
  using um_ukca_init_mod::fldname_atmos_h2402;
  using um_ukca_init_mod::fldname_atmos_hfc125;
  using um_ukca_init_mod::fldname_atmos_hfc134a;
  using um_ukca_init_mod::fldname_atmos_hcfc141b;
  using um_ukca_init_mod::fldname_atmos_hcfc142b;
  using um_ukca_init_mod::fldname_atmos_hcfc22;
  using um_ukca_init_mod::fldname_atmos_mebr;
  using um_ukca_init_mod::fldname_atmos_meccl3;
  using um_ukca_init_mod::fldname_atmos_mecl;
  using um_ukca_init_mod::fldname_atmos_n2;
  using um_ukca_init_mod::fldname_atmos_n2o;
  using um_ukca_init_mod::fldname_atmos_o2;
  using um_ukca_init_mod::fldname_cv_base;
  using um_ukca_init_mod::fldname_cv_top;
  using um_ukca_init_mod::fldname_surf_albedo;
  using um_ukca_init_mod::fldname_grid_surf_area;
  using um_ukca_init_mod::fldname_cv_cloud_lwp;
  using um_ukca_init_mod::fldname_area_cloud_frac;
  using um_ukca_init_mod::fldname_conv_cloud_amount;
  using um_ukca_init_mod::fldname_grid_volume;
  using um_ukca_init_mod::fldname_grid_airmass;
  using um_ukca_init_mod::nlev_ent_tr_mix;
  using chemistry_config_mod::chem_scheme;
  using chemistry_config_mod::chem_scheme_strattrop;
  using nlsizes_namelist_mod::bl_levels;
  using planet_constants_mod::p_zero;
  using planet_constants_mod::kappa;
  using planet_constants_mod::planet_radius;
  using jules_surface_types_mod::npft;
  using jules_surface_types_mod::ntype;
  using jules_surface_mod::l_urban2t;
  using jules_sea_seaice_mod::nice;
  using jules_urban_mod::l_moruses;
  using ancil_info::nsoilt;
  using theta_field_sizes::t_i_length;
  using theta_field_sizes::t_j_length;
  const auto& ukca_diag_status_inactive = ukca_diagnostics_type_mod::diag_status_inactive;
  V1<double> o3p{o3p_p, 1};
  V1<double> o1d{o1d_p, 1};
  V1<double> o3{o3_p, 1};
  V1<double> n{n_p, 1};
  V1<double> no{no_p, 1};
  V1<double> no3{no3_p, 1};
  V1<double> lumped_n{lumped_n_p, 1};
  V1<double> no2{no2_p, 1};
  V1<double> n2o5{n2o5_p, 1};
  V1<double> ho2no2{ho2no2_p, 1};
  V1<double> hono2{hono2_p, 1};
  V1<double> h2o2{h2o2_p, 1};
  V1<double> ch4{ch4_p, 1};
  V1<double> co{co_p, 1};
  V1<double> hcho{hcho_p, 1};
  V1<double> meoo{meoo_p, 1};
  V1<double> meooh{meooh_p, 1};
  V1<double> h{h_p, 1};
  V1<double> oh{oh_p, 1};
  V1<double> ho2{ho2_p, 1};
  V1<double> cl{cl_p, 1};
  V1<double> cl2o2{cl2o2_p, 1};
  V1<double> clo{clo_p, 1};
  V1<double> oclo{oclo_p, 1};
  V1<double> br{br_p, 1};
  V1<double> lumped_br{lumped_br_p, 1};
  V1<double> bro{bro_p, 1};
  V1<double> brcl{brcl_p, 1};
  V1<double> brono2{brono2_p, 1};
  V1<double> n2o{n2o_p, 1};
  V1<double> lumped_cl{lumped_cl_p, 1};
  V1<double> hcl{hcl_p, 1};
  V1<double> hocl{hocl_p, 1};
  V1<double> hbr{hbr_p, 1};
  V1<double> hobr{hobr_p, 1};
  V1<double> clono2{clono2_p, 1};
  V1<double> cfcl3{cfcl3_p, 1};
  V1<double> cf2cl2{cf2cl2_p, 1};
  V1<double> mebr{mebr_p, 1};
  V1<double> hono{hono_p, 1};
  V1<double> c2h6{c2h6_p, 1};
  V1<double> etoo{etoo_p, 1};
  V1<double> etooh{etooh_p, 1};
  V1<double> mecho{mecho_p, 1};
  V1<double> meco3{meco3_p, 1};
  V1<double> pan{pan_p, 1};
  V1<double> c3h8{c3h8_p, 1};
  V1<double> n_proo{n_proo_p, 1};
  V1<double> i_proo{i_proo_p, 1};
  V1<double> n_prooh{n_prooh_p, 1};
  V1<double> i_prooh{i_prooh_p, 1};
  V1<double> etcho{etcho_p, 1};
  V1<double> etco3{etco3_p, 1};
  V1<double> me2co{me2co_p, 1};
  V1<double> mecoch2oo{mecoch2oo_p, 1};
  V1<double> mecoch2ooh{mecoch2ooh_p, 1};
  V1<double> ppan{ppan_p, 1};
  V1<double> meono2{meono2_p, 1};
  V1<double> c5h8{c5h8_p, 1};
  V1<double> iso2{iso2_p, 1};
  V1<double> isooh{isooh_p, 1};
  V1<double> ison{ison_p, 1};
  V1<double> macr{macr_p, 1};
  V1<double> macro2{macro2_p, 1};
  V1<double> macrooh{macrooh_p, 1};
  V1<double> mpan{mpan_p, 1};
  V1<double> hacet{hacet_p, 1};
  V1<double> mgly{mgly_p, 1};
  V1<double> nald{nald_p, 1};
  V1<double> hcooh{hcooh_p, 1};
  V1<double> meco3h{meco3h_p, 1};
  V1<double> meco2h{meco2h_p, 1};
  V1<double> h2{h2_p, 1};
  V1<double> meoh{meoh_p, 1};
  V1<double> msa{msa_p, 1};
  V1<double> nh3{nh3_p, 1};
  V1<double> cs2{cs2_p, 1};
  V1<double> csul{csul_p, 1};
  V1<double> h2s{h2s_p, 1};
  V1<double> so3{so3_p, 1};
  V1<double> passive_o3{passive_o3_p, 1};
  V1<double> age_of_air{age_of_air_p, 1};
  V1<double> dms{dms_p, 1};
  V1<double> so2{so2_p, 1};
  V1<double> h2so4{h2so4_p, 1};
  V1<double> dmso{dmso_p, 1};
  V1<double> monoterpene{monoterpene_p, 1};
  V1<double> secondary_organic{secondary_organic_p, 1};
  V1<double> n_nuc_sol{n_nuc_sol_p, 1};
  V1<double> nuc_sol_su{nuc_sol_su_p, 1};
  V1<double> nuc_sol_om{nuc_sol_om_p, 1};
  V1<double> n_ait_sol{n_ait_sol_p, 1};
  V1<double> ait_sol_su{ait_sol_su_p, 1};
  V1<double> ait_sol_bc{ait_sol_bc_p, 1};
  V1<double> ait_sol_om{ait_sol_om_p, 1};
  V1<double> n_acc_sol{n_acc_sol_p, 1};
  V1<double> acc_sol_su{acc_sol_su_p, 1};
  V1<double> acc_sol_bc{acc_sol_bc_p, 1};
  V1<double> acc_sol_om{acc_sol_om_p, 1};
  V1<double> acc_sol_ss{acc_sol_ss_p, 1};
  V1<double> n_cor_sol{n_cor_sol_p, 1};
  V1<double> cor_sol_su{cor_sol_su_p, 1};
  V1<double> cor_sol_bc{cor_sol_bc_p, 1};
  V1<double> cor_sol_om{cor_sol_om_p, 1};
  V1<double> cor_sol_ss{cor_sol_ss_p, 1};
  V1<double> n_ait_ins{n_ait_ins_p, 1};
  V1<double> ait_ins_bc{ait_ins_bc_p, 1};
  V1<double> ait_ins_om{ait_ins_om_p, 1};
  V1<double> n_acc_ins{n_acc_ins_p, 1};
  V1<double> acc_ins_du{acc_ins_du_p, 1};
  V1<double> n_cor_ins{n_cor_ins_p, 1};
  V1<double> cor_ins_du{cor_ins_du_p, 1};
  V1<double> cloud_drop_no_conc{cloud_drop_no_conc_p, 1};
  V1<double> drydp_ait_sol{drydp_ait_sol_p, 1};
  V1<double> drydp_acc_sol{drydp_acc_sol_p, 1};
  V1<double> drydp_cor_sol{drydp_cor_sol_p, 1};
  V1<double> drydp_ait_ins{drydp_ait_ins_p, 1};
  V1<double> drydp_acc_ins{drydp_acc_ins_p, 1};
  V1<double> drydp_cor_ins{drydp_cor_ins_p, 1};
  V1<double> wetdp_ait_sol{wetdp_ait_sol_p, 1};
  V1<double> wetdp_acc_sol{wetdp_acc_sol_p, 1};
  V1<double> wetdp_cor_sol{wetdp_cor_sol_p, 1};
  V1<double> rhopar_ait_sol{rhopar_ait_sol_p, 1};
  V1<double> rhopar_acc_sol{rhopar_acc_sol_p, 1};
  V1<double> rhopar_cor_sol{rhopar_cor_sol_p, 1};
  V1<double> rhopar_ait_ins{rhopar_ait_ins_p, 1};
  V1<double> rhopar_acc_ins{rhopar_acc_ins_p, 1};
  V1<double> rhopar_cor_ins{rhopar_cor_ins_p, 1};
  V1<double> pvol_wat_ait_sol{pvol_wat_ait_sol_p, 1};
  V1<double> pvol_wat_acc_sol{pvol_wat_acc_sol_p, 1};
  V1<double> pvol_wat_cor_sol{pvol_wat_cor_sol_p, 1};
  V1<double> pvol_su_ait_sol{pvol_su_ait_sol_p, 1};
  V1<double> pvol_bc_ait_sol{pvol_bc_ait_sol_p, 1};
  V1<double> pvol_om_ait_sol{pvol_om_ait_sol_p, 1};
  V1<double> pvol_su_acc_sol{pvol_su_acc_sol_p, 1};
  V1<double> pvol_bc_acc_sol{pvol_bc_acc_sol_p, 1};
  V1<double> pvol_om_acc_sol{pvol_om_acc_sol_p, 1};
  V1<double> pvol_ss_acc_sol{pvol_ss_acc_sol_p, 1};
  V1<double> pvol_su_cor_sol{pvol_su_cor_sol_p, 1};
  V1<double> pvol_bc_cor_sol{pvol_bc_cor_sol_p, 1};
  V1<double> pvol_om_cor_sol{pvol_om_cor_sol_p, 1};
  V1<double> pvol_ss_cor_sol{pvol_ss_cor_sol_p, 1};
  V1<double> pvol_bc_ait_ins{pvol_bc_ait_ins_p, 1};
  V1<double> pvol_om_ait_ins{pvol_om_ait_ins_p, 1};
  V1<double> pvol_du_acc_ins{pvol_du_acc_ins_p, 1};
  V1<double> pvol_du_cor_ins{pvol_du_cor_ins_p, 1};
  V1<double> diagnostics_fullht_real{diagnostics_fullht_real_p, 1};
  V1<double> theta_wth{theta_wth_p, 1};
  V1<double> exner_in_w3{exner_in_w3_p, 1};
  V1<double> exner_in_wth{exner_in_wth_p, 1};
  V1<double> u3_in_wth{u3_in_wth_p, 1};
  V1<double> m_v_n{m_v_n_p, 1};
  V1<double> m_cl_n{m_cl_n_p, 1};
  V1<double> m_cf_n{m_cf_n_p, 1};
  V1<double> height_w3{height_w3_p, 1};
  V1<double> wetrho_in_wth{wetrho_in_wth_p, 1};
  V1<double> detj_shifted{detj_shifted_p, 1};
  V1<double> height_wth{height_wth_p, 1};
  V1<double> ls_rain_3d{ls_rain_3d_p, 1};
  V1<double> ls_snow_3d{ls_snow_3d_p, 1};
  V1<double> autoconv{autoconv_p, 1};
  V1<double> accretion{accretion_p, 1};
  V1<double> rim_cry{rim_cry_p, 1};
  V1<double> rim_agg{rim_agg_p, 1};
  V1<double> tke_bl{tke_bl_p, 1};
  V1<double> conv_rain_3d{conv_rain_3d_p, 1};
  V1<double> conv_snow_3d{conv_snow_3d_p, 1};
  V1<double> conv_cloud_amount{conv_cloud_amount_p, 1};
  V1<double> area_cloud_frac{area_cloud_frac_p, 1};
  V1<double> cf_bulk{cf_bulk_p, 1};
  V1<double> cf_liq{cf_liq_p, 1};
  V1<double> tile_fraction{tile_fraction_p, 1};
  V1<double> tile_temperature{tile_temperature_p, 1};
  V1<double> tile_heat_flux{tile_heat_flux_p, 1};
  V1<double> gc_tile{gc_tile_p, 1};
  V1<double> leaf_area_index{leaf_area_index_p, 1};
  V1<double> canopy_height{canopy_height_p, 1};
  V1<double> soil_moisture{soil_moisture_p, 1};
  V1<double> latitude{latitude_p, 1};
  V1<double> longitude{longitude_p, 1};
  V1<double> grid_surf_area{grid_surf_area_p, 1};
  V1<double> sin_stellar_declination_rts{sin_stellar_declination_rts_p, 1};
  V1<double> stellar_eqn_of_time_rts{stellar_eqn_of_time_rts_p, 1};
  V1<double> soil_roughness{soil_roughness_p, 1};
  V1<double> z0m{z0m_p, 1};
  V1<double> urbztm{urbztm_p, 1};
  V1<double> ustar{ustar_p, 1};
  V1<double> wspd10m{wspd10m_p, 1};
  V1<double> chloro_sea{chloro_sea_p, 1};
  V1<double> zh{zh_p, 1};
  V1<double> wetrho_in_w3{wetrho_in_w3_p, 1};
  V1<double> rhokh_bl{rhokh_bl_p, 1};
  V1<double> rdz_tq_bl{rdz_tq_bl_p, 1};
  V1<double> dtrdz_tq_bl{dtrdz_tq_bl_p, 1};
  V1<double> zhsc{zhsc_p, 1};
  V1<double> conv_cloud_lwp{conv_cloud_lwp_p, 1};
  V1<double> surf_albedo{surf_albedo_p, 1};
  V1<double> conv_cloud_base{conv_cloud_base_p, 1};
  V1<double> conv_cloud_top{conv_cloud_top_p, 1};
  V1<int> level_ent{level_ent_p, 1};
  V1<int> level_ent_dsc{level_ent_dsc_p, 1};
  V1<double> ent_we_lim{ent_we_lim_p, 1};
  V1<double> ent_t_frac{ent_t_frac_p, 1};
  V1<double> ent_zrzi{ent_zrzi_p, 1};
  V1<double> ent_we_lim_dsc{ent_we_lim_dsc_p, 1};
  V1<double> ent_t_frac_dsc{ent_t_frac_dsc_p, 1};
  V1<double> ent_zrzi_dsc{ent_zrzi_dsc_p, 1};
  V1<double> h2o2_limit{h2o2_limit_p, 1};
  V1<double> dms_conc_ocean{dms_conc_ocean_p, 1};
  V1<double> dust_flux{dust_flux_p, 1};
  V1<double> surf_wetness{surf_wetness_p, 1};
  V1<double> emiss_c2h6{emiss_c2h6_p, 1};
  V1<double> emiss_c3h8{emiss_c3h8_p, 1};
  V1<double> emiss_c5h8{emiss_c5h8_p, 1};
  V1<double> emiss_ch4{emiss_ch4_p, 1};
  V1<double> emiss_co{emiss_co_p, 1};
  V1<double> emiss_hcho{emiss_hcho_p, 1};
  V1<double> emiss_me2co{emiss_me2co_p, 1};
  V1<double> emiss_mecho{emiss_mecho_p, 1};
  V1<double> emiss_meoh{emiss_meoh_p, 1};
  V1<double> emiss_nh3{emiss_nh3_p, 1};
  V1<double> emiss_no{emiss_no_p, 1};
  V1<double> emiss_bc_biofuel{emiss_bc_biofuel_p, 1};
  V1<double> emiss_bc_biomass_high{emiss_bc_biomass_high_p, 1};
  V1<double> emiss_bc_biomass_low{emiss_bc_biomass_low_p, 1};
  V1<double> emiss_bc_fossil{emiss_bc_fossil_p, 1};
  V1<double> emiss_dms_land{emiss_dms_land_p, 1};
  V1<double> emiss_monoterp{emiss_monoterp_p, 1};
  V1<double> emiss_om_biofuel{emiss_om_biofuel_p, 1};
  V1<double> emiss_om_biomass_high{emiss_om_biomass_high_p, 1};
  V1<double> emiss_om_biomass_low{emiss_om_biomass_low_p, 1};
  V1<double> emiss_om_fossil{emiss_om_fossil_p, 1};
  V1<double> emiss_so2_high{emiss_so2_high_p, 1};
  V1<double> emiss_so2_low{emiss_so2_low_p, 1};
  V1<double> emiss_no_aircrft{emiss_no_aircrft_p, 1};
  V1<double> emiss_bc_biomass{emiss_bc_biomass_p, 1};
  V1<double> emiss_om_biomass{emiss_om_biomass_p, 1};
  V1<double> emiss_so2_nat{emiss_so2_nat_p, 1};
  V1<double> photol_rates{photol_rates_p, 1};
  V2<int> map_wth{map_wth_p, 1, (ndf_wth), 1, (seg_len)};
  V2<int> map_wdiag{map_wdiag_p, 1, (ndf_wdiag), 1, (seg_len)};
  V2<int> map_w3{map_w3_p, 1, (ndf_w3), 1, (seg_len)};
  V2<int> map_tile{map_tile_p, 1, (ndf_tile), 1, (seg_len)};
  V2<int> map_pft{map_pft_p, 1, (ndf_pft), 1, (seg_len)};
  V2<int> map_soil{map_soil_p, 1, (ndf_soil), 1, (seg_len)};
  V2<int> map_2d{map_2d_p, 1, (ndf_2d), 1, (seg_len)};
  V2<int> map_ent{map_ent_p, 1, (ndf_ent), 1, (seg_len)};
  V2<int> map_dust{map_dust_p, 1, (ndf_dust), 1, (seg_len)};
  V2<int> map_nphot{map_nphot_p, 1, (ndf_nphot), 1, (seg_len)};
  const double tol = 1.0e-10;
  const double raincrit = (0.5 / rsec_per_day);
  const double ztodry = (3.0 * rsec_per_hour);
  [[maybe_unused]] A1<int> current_time(1, 7);
  [[maybe_unused]] A1<int> previous_time(1, 7);
  [[maybe_unused]] A4<double> tracer;
  [[maybe_unused]] A4<double> ntp;
  [[maybe_unused]] A3<double> r_theta_levels(1, seg_len, 1, 1, 0, nlayers);
  [[maybe_unused]] A3<double> r_rho_levels(1, seg_len, 1, 1, 1, nlayers);
  [[maybe_unused]] A3<int> environ_flat_integer;
  [[maybe_unused]] A1<double> environ_scalar_real;
  [[maybe_unused]] A3<double> environ_flat_real;
  [[maybe_unused]] A3<double> environ_landtile_real;
  [[maybe_unused]] A3<double> environ_landpft_real;
  [[maybe_unused]] A3<double> emissions_flat;
  [[maybe_unused]] A4<double> environ_flatpft_real;
  [[maybe_unused]] A3<lg> environ_landtile_logical;
  [[maybe_unused]] A3<lg> environ_flat_logical;
  [[maybe_unused]] A1<double> z0m_soil_gb;
  [[maybe_unused]] A4<double> environ_fullht_real;
  [[maybe_unused]] A4<double> environ_fullht0_real;
  [[maybe_unused]] A4<double> environ_fullhtp1_real;
  [[maybe_unused]] A4<double> environ_bllev_real;
  [[maybe_unused]] A4<double> environ_entlev_real;
  [[maybe_unused]] A4<double> emissions_fullht;
  [[maybe_unused]] A3<double> p_theta_lev;
  [[maybe_unused]] A3<double> rel_humid;
  [[maybe_unused]] A3<double> rel_humid_clear_sky;
  [[maybe_unused]] A3<double> svp;
  [[maybe_unused]] A2<double> environ_land_real;
  [[maybe_unused]] A2<double> z0_surft;
  [[maybe_unused]] A2<double> lai_pft;
  [[maybe_unused]] A2<double> canht_pft;
  [[maybe_unused]] A2<lg> l_tile_active;
  [[maybe_unused]] A2<double> catch_snow_surft;
  [[maybe_unused]] A2<double> catch_surft;
  [[maybe_unused]] A2<double> z0h_bare_surft;
  [[maybe_unused]] A5<double> environ_fullhtphot_real;
  [[maybe_unused]] A4<double> diag_fullht_real;
  [[maybe_unused]] A1<int> idiag_status_3d(1, n_req_ukca_diags_3d);
  [[maybe_unused]] int m_fields = uninit_value<int>();
  [[maybe_unused]] int n_land_pts = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int m = uninit_value<int>();
  [[maybe_unused]] int jp1 = uninit_value<int>();
  [[maybe_unused]] int jp2 = uninit_value<int>();
  [[maybe_unused]] int error_code = uninit_value<int>();
  [[maybe_unused]] int nlayers_plus_one = uninit_value<int>();
  [[maybe_unused]] A3<double> t_theta_lev;
  [[maybe_unused]] A3<double> m_v_n_um;
  [[maybe_unused]] A3<double> m_cf_n_um;
  [[maybe_unused]] A3<double> cf_liq_um;
  [[maybe_unused]] A3<double> cf_bulk_um;
  [[maybe_unused]] A1<double> frac_land(1, seg_len);
  [[maybe_unused]] A1<double> frac_sea(1, seg_len);
  [[maybe_unused]] A1<double> frac_seaice(1, seg_len);
  [[maybe_unused]] A1<double> meanval(1, seg_len);
  [[maybe_unused]] double exner_rho_top = uninit_value<double>();
  [[maybe_unused]] double exner_theta_top = uninit_value<double>();
  [[maybe_unused]] lg l_req_rel_humid = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_req_rel_humid_clear_sky = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_req_svp = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_req_p_theta_lev = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_req_grid_vol = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_land_any = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] A2<lg> land_sea_mask(1, seg_len, 1, 1);
  using um_ukca_init_mod::env_names_fullhtphot_real;
  using um_ukca_init_mod::fldname_photol_rates;
  using um_ukca_init_mod::n_phot_spc;
  ainfo_data_type ainfo_data;
  ainfo_type ainfo;
  urban_param_data_type urban_param_data;
  urban_param_type urban_param;
  [[maybe_unused]] double tot_precip = uninit_value<double>();
  [[maybe_unused]] A3<double> grid_volume(1, seg_len, 1, 1, 1, nlayers);
  std::string ukca_errmsg;
  std::string ukca_errproc;
  m_fields = tracer_names.size();
  tracer = A4<double>(1, seg_len, 1, 1, 1, nlayers, 1, m_fields);
  { const int _e1 = m_fields;
  for (m = 1; m <= _e1; ++m) {
    { const auto _c2 = tracer_names(m);
    if (fstreq(std::string(_c2), std::string(fldname_o3p))) {
      { const int _e3f = seg_len;
      for (i = 1; i <= _e3f; ++i) {
        { const int _e4f = nlayers;
        for (k = 1; k <= _e4f; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(o3p((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_o3))) {
      { const int _e5f = seg_len;
      for (i = 1; i <= _e5f; ++i) {
        { const int _e6f = nlayers;
        for (k = 1; k <= _e6f; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(o3((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_n))) {
      { const int _e7f = seg_len;
      for (i = 1; i <= _e7f; ++i) {
        { const int _e8f = nlayers;
        for (k = 1; k <= _e8f; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(n((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_no))) {
      { const int _e9f = seg_len;
      for (i = 1; i <= _e9f; ++i) {
        { const int _e10f = nlayers;
        for (k = 1; k <= _e10f; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(no((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_no3))) {
      { const int _e11f = seg_len;
      for (i = 1; i <= _e11f; ++i) {
        { const int _e12f = nlayers;
        for (k = 1; k <= _e12f; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(no3((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_lumped_n))) {
      { const int _e13f = seg_len;
      for (i = 1; i <= _e13f; ++i) {
        { const int _e14f = nlayers;
        for (k = 1; k <= _e14f; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(lumped_n((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_n2o5))) {
      { const int _e15f = seg_len;
      for (i = 1; i <= _e15f; ++i) {
        { const int _e16f = nlayers;
        for (k = 1; k <= _e16f; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(n2o5((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_ho2no2))) {
      { const int _e17f = seg_len;
      for (i = 1; i <= _e17f; ++i) {
        { const int _e18f = nlayers;
        for (k = 1; k <= _e18f; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(ho2no2((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_hono2))) {
      { const int _e19f = seg_len;
      for (i = 1; i <= _e19f; ++i) {
        { const int _e20f = nlayers;
        for (k = 1; k <= _e20f; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(hono2((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_h2o2))) {
      { const int _e3 = seg_len;
      for (i = 1; i <= _e3; ++i) {
        { const int _e4 = nlayers;
        for (k = 1; k <= _e4; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(h2o2((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_ch4))) {
      { const int _e23 = seg_len;
      for (i = 1; i <= _e23; ++i) {
        { const int _e24 = nlayers;
        for (k = 1; k <= _e24; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(ch4((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_co))) {
      { const int _e25 = seg_len;
      for (i = 1; i <= _e25; ++i) {
        { const int _e26 = nlayers;
        for (k = 1; k <= _e26; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(co((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_hcho))) {
      { const int _e27 = seg_len;
      for (i = 1; i <= _e27; ++i) {
        { const int _e28 = nlayers;
        for (k = 1; k <= _e28; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(hcho((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_meoo))) {
      { const int _e29 = seg_len;
      for (i = 1; i <= _e29; ++i) {
        { const int _e30 = nlayers;
        for (k = 1; k <= _e30; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(meoo((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_meooh))) {
      { const int _e31 = seg_len;
      for (i = 1; i <= _e31; ++i) {
        { const int _e32 = nlayers;
        for (k = 1; k <= _e32; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(meooh((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_h))) {
      { const int _e33 = seg_len;
      for (i = 1; i <= _e33; ++i) {
        { const int _e34 = nlayers;
        for (k = 1; k <= _e34; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(h((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_ch2o))) {
      { const int _e35 = seg_len;
      for (i = 1; i <= _e35; ++i) {
        { const int _e36 = nlayers;
        for (k = 1; k <= _e36; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(m_v_n((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_oh))) {
      { const int _e37 = seg_len;
      for (i = 1; i <= _e37; ++i) {
        { const int _e38 = nlayers;
        for (k = 1; k <= _e38; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(oh((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_ho2))) {
      { const int _e39 = seg_len;
      for (i = 1; i <= _e39; ++i) {
        { const int _e40 = nlayers;
        for (k = 1; k <= _e40; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(ho2((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_cl))) {
      { const int _e41 = seg_len;
      for (i = 1; i <= _e41; ++i) {
        { const int _e42 = nlayers;
        for (k = 1; k <= _e42; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(cl((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_cl2o2))) {
      { const int _e43 = seg_len;
      for (i = 1; i <= _e43; ++i) {
        { const int _e44 = nlayers;
        for (k = 1; k <= _e44; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(cl2o2((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_clo))) {
      { const int _e45 = seg_len;
      for (i = 1; i <= _e45; ++i) {
        { const int _e46 = nlayers;
        for (k = 1; k <= _e46; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(clo((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_oclo))) {
      { const int _e47 = seg_len;
      for (i = 1; i <= _e47; ++i) {
        { const int _e48 = nlayers;
        for (k = 1; k <= _e48; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(oclo((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_br))) {
      { const int _e49 = seg_len;
      for (i = 1; i <= _e49; ++i) {
        { const int _e50 = nlayers;
        for (k = 1; k <= _e50; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(br((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_lumped_br))) {
      { const int _e51 = seg_len;
      for (i = 1; i <= _e51; ++i) {
        { const int _e52 = nlayers;
        for (k = 1; k <= _e52; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(lumped_br((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_brcl))) {
      { const int _e53 = seg_len;
      for (i = 1; i <= _e53; ++i) {
        { const int _e54 = nlayers;
        for (k = 1; k <= _e54; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(brcl((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_brono2))) {
      { const int _e55 = seg_len;
      for (i = 1; i <= _e55; ++i) {
        { const int _e56 = nlayers;
        for (k = 1; k <= _e56; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(brono2((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_n2o))) {
      { const int _e57 = seg_len;
      for (i = 1; i <= _e57; ++i) {
        { const int _e58 = nlayers;
        for (k = 1; k <= _e58; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(n2o((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_lumped_cl))) {
      { const int _e59 = seg_len;
      for (i = 1; i <= _e59; ++i) {
        { const int _e60 = nlayers;
        for (k = 1; k <= _e60; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(lumped_cl((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_hocl))) {
      { const int _e61 = seg_len;
      for (i = 1; i <= _e61; ++i) {
        { const int _e62 = nlayers;
        for (k = 1; k <= _e62; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(hocl((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_hbr))) {
      { const int _e63 = seg_len;
      for (i = 1; i <= _e63; ++i) {
        { const int _e64 = nlayers;
        for (k = 1; k <= _e64; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(hbr((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_hobr))) {
      { const int _e65 = seg_len;
      for (i = 1; i <= _e65; ++i) {
        { const int _e66 = nlayers;
        for (k = 1; k <= _e66; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(hobr((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_clono2))) {
      { const int _e67 = seg_len;
      for (i = 1; i <= _e67; ++i) {
        { const int _e68 = nlayers;
        for (k = 1; k <= _e68; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(clono2((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_cfcl3))) {
      { const int _e69 = seg_len;
      for (i = 1; i <= _e69; ++i) {
        { const int _e70 = nlayers;
        for (k = 1; k <= _e70; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(cfcl3((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_cf2cl2))) {
      { const int _e71 = seg_len;
      for (i = 1; i <= _e71; ++i) {
        { const int _e72 = nlayers;
        for (k = 1; k <= _e72; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(cf2cl2((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_mebr))) {
      { const int _e73 = seg_len;
      for (i = 1; i <= _e73; ++i) {
        { const int _e74 = nlayers;
        for (k = 1; k <= _e74; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(mebr((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_hono))) {
      { const int _e75 = seg_len;
      for (i = 1; i <= _e75; ++i) {
        { const int _e76 = nlayers;
        for (k = 1; k <= _e76; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(hono((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_c2h6))) {
      { const int _e77 = seg_len;
      for (i = 1; i <= _e77; ++i) {
        { const int _e78 = nlayers;
        for (k = 1; k <= _e78; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(c2h6((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_etoo))) {
      { const int _e79 = seg_len;
      for (i = 1; i <= _e79; ++i) {
        { const int _e80 = nlayers;
        for (k = 1; k <= _e80; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(etoo((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_etooh))) {
      { const int _e81 = seg_len;
      for (i = 1; i <= _e81; ++i) {
        { const int _e82 = nlayers;
        for (k = 1; k <= _e82; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(etooh((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_mecho))) {
      { const int _e83 = seg_len;
      for (i = 1; i <= _e83; ++i) {
        { const int _e84 = nlayers;
        for (k = 1; k <= _e84; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(mecho((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_meco3))) {
      { const int _e85 = seg_len;
      for (i = 1; i <= _e85; ++i) {
        { const int _e86 = nlayers;
        for (k = 1; k <= _e86; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(meco3((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_pan))) {
      { const int _e87 = seg_len;
      for (i = 1; i <= _e87; ++i) {
        { const int _e88 = nlayers;
        for (k = 1; k <= _e88; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(pan((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_c3h8))) {
      { const int _e89 = seg_len;
      for (i = 1; i <= _e89; ++i) {
        { const int _e90 = nlayers;
        for (k = 1; k <= _e90; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(c3h8((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_n_proo))) {
      { const int _e91 = seg_len;
      for (i = 1; i <= _e91; ++i) {
        { const int _e92 = nlayers;
        for (k = 1; k <= _e92; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(n_proo((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_i_proo))) {
      { const int _e93 = seg_len;
      for (i = 1; i <= _e93; ++i) {
        { const int _e94 = nlayers;
        for (k = 1; k <= _e94; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(i_proo((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_n_prooh))) {
      { const int _e95 = seg_len;
      for (i = 1; i <= _e95; ++i) {
        { const int _e96 = nlayers;
        for (k = 1; k <= _e96; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(n_prooh((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_i_prooh))) {
      { const int _e97 = seg_len;
      for (i = 1; i <= _e97; ++i) {
        { const int _e98 = nlayers;
        for (k = 1; k <= _e98; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(i_prooh((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_etcho))) {
      { const int _e99 = seg_len;
      for (i = 1; i <= _e99; ++i) {
        { const int _e100 = nlayers;
        for (k = 1; k <= _e100; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(etcho((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_etco3))) {
      { const int _e101 = seg_len;
      for (i = 1; i <= _e101; ++i) {
        { const int _e102 = nlayers;
        for (k = 1; k <= _e102; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(etco3((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_me2co))) {
      { const int _e103 = seg_len;
      for (i = 1; i <= _e103; ++i) {
        { const int _e104 = nlayers;
        for (k = 1; k <= _e104; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(me2co((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_mecoch2oo))) {
      { const int _e105 = seg_len;
      for (i = 1; i <= _e105; ++i) {
        { const int _e106 = nlayers;
        for (k = 1; k <= _e106; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(mecoch2oo((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_mecoch2ooh))) {
      { const int _e107 = seg_len;
      for (i = 1; i <= _e107; ++i) {
        { const int _e108 = nlayers;
        for (k = 1; k <= _e108; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(mecoch2ooh((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_ppan))) {
      { const int _e109 = seg_len;
      for (i = 1; i <= _e109; ++i) {
        { const int _e110 = nlayers;
        for (k = 1; k <= _e110; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(ppan((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_meono2))) {
      { const int _e111 = seg_len;
      for (i = 1; i <= _e111; ++i) {
        { const int _e112 = nlayers;
        for (k = 1; k <= _e112; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(meono2((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_c5h8))) {
      { const int _e113 = seg_len;
      for (i = 1; i <= _e113; ++i) {
        { const int _e114 = nlayers;
        for (k = 1; k <= _e114; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(c5h8((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_iso2))) {
      { const int _e115 = seg_len;
      for (i = 1; i <= _e115; ++i) {
        { const int _e116 = nlayers;
        for (k = 1; k <= _e116; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(iso2((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_isooh))) {
      { const int _e117 = seg_len;
      for (i = 1; i <= _e117; ++i) {
        { const int _e118 = nlayers;
        for (k = 1; k <= _e118; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(isooh((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_ison))) {
      { const int _e119 = seg_len;
      for (i = 1; i <= _e119; ++i) {
        { const int _e120 = nlayers;
        for (k = 1; k <= _e120; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(ison((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_macr))) {
      { const int _e121 = seg_len;
      for (i = 1; i <= _e121; ++i) {
        { const int _e122 = nlayers;
        for (k = 1; k <= _e122; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(macr((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_macrooh))) {
      { const int _e123 = seg_len;
      for (i = 1; i <= _e123; ++i) {
        { const int _e124 = nlayers;
        for (k = 1; k <= _e124; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(macrooh((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_macro2))) {
      { const int _e125 = seg_len;
      for (i = 1; i <= _e125; ++i) {
        { const int _e126 = nlayers;
        for (k = 1; k <= _e126; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(macro2((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_mpan))) {
      { const int _e127 = seg_len;
      for (i = 1; i <= _e127; ++i) {
        { const int _e128 = nlayers;
        for (k = 1; k <= _e128; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(mpan((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_hacet))) {
      { const int _e129 = seg_len;
      for (i = 1; i <= _e129; ++i) {
        { const int _e130 = nlayers;
        for (k = 1; k <= _e130; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(hacet((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_mgly))) {
      { const int _e131 = seg_len;
      for (i = 1; i <= _e131; ++i) {
        { const int _e132 = nlayers;
        for (k = 1; k <= _e132; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(mgly((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_nald))) {
      { const int _e133 = seg_len;
      for (i = 1; i <= _e133; ++i) {
        { const int _e134 = nlayers;
        for (k = 1; k <= _e134; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(nald((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_hcooh))) {
      { const int _e135 = seg_len;
      for (i = 1; i <= _e135; ++i) {
        { const int _e136 = nlayers;
        for (k = 1; k <= _e136; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(hcooh((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_meco3h))) {
      { const int _e137 = seg_len;
      for (i = 1; i <= _e137; ++i) {
        { const int _e138 = nlayers;
        for (k = 1; k <= _e138; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(meco3h((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_meco2h))) {
      { const int _e139 = seg_len;
      for (i = 1; i <= _e139; ++i) {
        { const int _e140 = nlayers;
        for (k = 1; k <= _e140; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(meco2h((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_h2))) {
      { const int _e141 = seg_len;
      for (i = 1; i <= _e141; ++i) {
        { const int _e142 = nlayers;
        for (k = 1; k <= _e142; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(h2((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_meoh))) {
      { const int _e143 = seg_len;
      for (i = 1; i <= _e143; ++i) {
        { const int _e144 = nlayers;
        for (k = 1; k <= _e144; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(meoh((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_msa))) {
      { const int _e145 = seg_len;
      for (i = 1; i <= _e145; ++i) {
        { const int _e146 = nlayers;
        for (k = 1; k <= _e146; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(msa((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_nh3))) {
      { const int _e147 = seg_len;
      for (i = 1; i <= _e147; ++i) {
        { const int _e148 = nlayers;
        for (k = 1; k <= _e148; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(nh3((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_cs2))) {
      { const int _e149 = seg_len;
      for (i = 1; i <= _e149; ++i) {
        { const int _e150 = nlayers;
        for (k = 1; k <= _e150; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(cs2((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_csul))) {
      { const int _e151 = seg_len;
      for (i = 1; i <= _e151; ++i) {
        { const int _e152 = nlayers;
        for (k = 1; k <= _e152; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(csul((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_h2s))) {
      { const int _e153 = seg_len;
      for (i = 1; i <= _e153; ++i) {
        { const int _e154 = nlayers;
        for (k = 1; k <= _e154; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(h2s((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_so3))) {
      { const int _e155 = seg_len;
      for (i = 1; i <= _e155; ++i) {
        { const int _e156 = nlayers;
        for (k = 1; k <= _e156; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(so3((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_passive_o3))) {
      { const int _e157 = seg_len;
      for (i = 1; i <= _e157; ++i) {
        { const int _e158 = nlayers;
        for (k = 1; k <= _e158; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(passive_o3((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_age_of_air))) {
      throw std::runtime_error("aerosol_ukca_code: lines 2318-2323 not ported (not run in the BOMEX reference)");
    }
    else if (fstreq(std::string(_c2), std::string(fldname_dms))) {
      { const int _e5 = seg_len;
      for (i = 1; i <= _e5; ++i) {
        { const int _e6 = nlayers;
        for (k = 1; k <= _e6; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(dms((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_so2))) {
      { const int _e7 = seg_len;
      for (i = 1; i <= _e7; ++i) {
        { const int _e8 = nlayers;
        for (k = 1; k <= _e8; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(so2((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_h2so4))) {
      { const int _e9 = seg_len;
      for (i = 1; i <= _e9; ++i) {
        { const int _e10 = nlayers;
        for (k = 1; k <= _e10; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(h2so4((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_dmso))) {
      { const int _e11 = seg_len;
      for (i = 1; i <= _e11; ++i) {
        { const int _e12 = nlayers;
        for (k = 1; k <= _e12; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(dmso((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_monoterpene))) {
      { const int _e13 = seg_len;
      for (i = 1; i <= _e13; ++i) {
        { const int _e14 = nlayers;
        for (k = 1; k <= _e14; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(monoterpene((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_secondary_organic))) {
      { const int _e15 = seg_len;
      for (i = 1; i <= _e15; ++i) {
        { const int _e16 = nlayers;
        for (k = 1; k <= _e16; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(secondary_organic((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_n_nuc_sol))) {
      { const int _e17 = seg_len;
      for (i = 1; i <= _e17; ++i) {
        { const int _e18 = nlayers;
        for (k = 1; k <= _e18; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(n_nuc_sol((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_nuc_sol_su))) {
      { const int _e19 = seg_len;
      for (i = 1; i <= _e19; ++i) {
        { const int _e20 = nlayers;
        for (k = 1; k <= _e20; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(nuc_sol_su((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_nuc_sol_om))) {
      { const int _e21 = seg_len;
      for (i = 1; i <= _e21; ++i) {
        { const int _e22 = nlayers;
        for (k = 1; k <= _e22; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(nuc_sol_om((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_n_ait_sol))) {
      { const int _e23 = seg_len;
      for (i = 1; i <= _e23; ++i) {
        { const int _e24 = nlayers;
        for (k = 1; k <= _e24; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(n_ait_sol((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_ait_sol_su))) {
      { const int _e25 = seg_len;
      for (i = 1; i <= _e25; ++i) {
        { const int _e26 = nlayers;
        for (k = 1; k <= _e26; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(ait_sol_su((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_ait_sol_bc))) {
      { const int _e27 = seg_len;
      for (i = 1; i <= _e27; ++i) {
        { const int _e28 = nlayers;
        for (k = 1; k <= _e28; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(ait_sol_bc((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_ait_sol_om))) {
      { const int _e29 = seg_len;
      for (i = 1; i <= _e29; ++i) {
        { const int _e30 = nlayers;
        for (k = 1; k <= _e30; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(ait_sol_om((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_n_acc_sol))) {
      { const int _e31 = seg_len;
      for (i = 1; i <= _e31; ++i) {
        { const int _e32 = nlayers;
        for (k = 1; k <= _e32; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(n_acc_sol((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_acc_sol_su))) {
      { const int _e33 = seg_len;
      for (i = 1; i <= _e33; ++i) {
        { const int _e34 = nlayers;
        for (k = 1; k <= _e34; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(acc_sol_su((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_acc_sol_bc))) {
      { const int _e35 = seg_len;
      for (i = 1; i <= _e35; ++i) {
        { const int _e36 = nlayers;
        for (k = 1; k <= _e36; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(acc_sol_bc((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_acc_sol_om))) {
      { const int _e37 = seg_len;
      for (i = 1; i <= _e37; ++i) {
        { const int _e38 = nlayers;
        for (k = 1; k <= _e38; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(acc_sol_om((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_acc_sol_ss))) {
      { const int _e39 = seg_len;
      for (i = 1; i <= _e39; ++i) {
        { const int _e40 = nlayers;
        for (k = 1; k <= _e40; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(acc_sol_ss((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_acc_sol_du))) {
      { const int _e41 = seg_len;
      for (i = 1; i <= _e41; ++i) {
        { const int _e42 = nlayers;
        for (k = 1; k <= _e42; ++k) {
          tracer(i, 1, k, m) = 0.0;
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_n_cor_sol))) {
      { const int _e43 = seg_len;
      for (i = 1; i <= _e43; ++i) {
        { const int _e44 = nlayers;
        for (k = 1; k <= _e44; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(n_cor_sol((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_cor_sol_su))) {
      { const int _e45 = seg_len;
      for (i = 1; i <= _e45; ++i) {
        { const int _e46 = nlayers;
        for (k = 1; k <= _e46; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(cor_sol_su((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_cor_sol_bc))) {
      { const int _e47 = seg_len;
      for (i = 1; i <= _e47; ++i) {
        { const int _e48 = nlayers;
        for (k = 1; k <= _e48; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(cor_sol_bc((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_cor_sol_om))) {
      { const int _e49 = seg_len;
      for (i = 1; i <= _e49; ++i) {
        { const int _e50 = nlayers;
        for (k = 1; k <= _e50; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(cor_sol_om((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_cor_sol_ss))) {
      { const int _e51 = seg_len;
      for (i = 1; i <= _e51; ++i) {
        { const int _e52 = nlayers;
        for (k = 1; k <= _e52; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(cor_sol_ss((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_cor_sol_du))) {
      { const int _e53 = seg_len;
      for (i = 1; i <= _e53; ++i) {
        { const int _e54 = nlayers;
        for (k = 1; k <= _e54; ++k) {
          tracer(i, 1, k, m) = 0.0;
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_n_ait_ins))) {
      { const int _e55 = seg_len;
      for (i = 1; i <= _e55; ++i) {
        { const int _e56 = nlayers;
        for (k = 1; k <= _e56; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(n_ait_ins((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_ait_ins_bc))) {
      { const int _e57 = seg_len;
      for (i = 1; i <= _e57; ++i) {
        { const int _e58 = nlayers;
        for (k = 1; k <= _e58; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(ait_ins_bc((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_ait_ins_om))) {
      { const int _e59 = seg_len;
      for (i = 1; i <= _e59; ++i) {
        { const int _e60 = nlayers;
        for (k = 1; k <= _e60; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(ait_ins_om((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_n_acc_ins))) {
      { const int _e61 = seg_len;
      for (i = 1; i <= _e61; ++i) {
        { const int _e62 = nlayers;
        for (k = 1; k <= _e62; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(n_acc_ins((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_acc_ins_du))) {
      { const int _e63 = seg_len;
      for (i = 1; i <= _e63; ++i) {
        { const int _e64 = nlayers;
        for (k = 1; k <= _e64; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(acc_ins_du((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_n_cor_ins))) {
      { const int _e65 = seg_len;
      for (i = 1; i <= _e65; ++i) {
        { const int _e66 = nlayers;
        for (k = 1; k <= _e66; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(n_cor_ins((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c2), std::string(fldname_cor_ins_du))) {
      { const int _e67 = seg_len;
      for (i = 1; i <= _e67; ++i) {
        { const int _e68 = nlayers;
        for (k = 1; k <= _e68; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(cor_ins_du((map_wth(1, i) + k)));
        } }
      } }
    }
    else {
    }
    }
  } }
  m_fields = ntp_names.size();
  ntp = A4<double>(1, seg_len, 1, 1, 1, nlayers, 1, m_fields);
  { const int _e69 = m_fields;
  for (m = 1; m <= _e69; ++m) {
    { const auto _c70 = ntp_names(m);
    if (fstreq(std::string(_c70), std::string(fldname_cloud_drop_no_conc))) {
      { const int _e71 = seg_len;
      for (i = 1; i <= _e71; ++i) {
        { const int _e72 = nlayers;
        for (k = 1; k <= _e72; ++k) {
          ntp(i, 1, k, m) = static_cast<double>(cloud_drop_no_conc((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c70), std::string(fldname_surfarea))) {
    }
    else if (fstreq(std::string(_c70), std::string(fldname_drydp_ait_sol))) {
      { const int _e73 = seg_len;
      for (i = 1; i <= _e73; ++i) {
        { const int _e74 = nlayers;
        for (k = 1; k <= _e74; ++k) {
          ntp(i, 1, k, m) = static_cast<double>(drydp_ait_sol((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c70), std::string(fldname_drydp_acc_sol))) {
      { const int _e75 = seg_len;
      for (i = 1; i <= _e75; ++i) {
        { const int _e76 = nlayers;
        for (k = 1; k <= _e76; ++k) {
          ntp(i, 1, k, m) = static_cast<double>(drydp_acc_sol((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c70), std::string(fldname_drydp_cor_sol))) {
      { const int _e77 = seg_len;
      for (i = 1; i <= _e77; ++i) {
        { const int _e78 = nlayers;
        for (k = 1; k <= _e78; ++k) {
          ntp(i, 1, k, m) = static_cast<double>(drydp_cor_sol((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c70), std::string(fldname_drydp_ait_ins))) {
      { const int _e79 = seg_len;
      for (i = 1; i <= _e79; ++i) {
        { const int _e80 = nlayers;
        for (k = 1; k <= _e80; ++k) {
          ntp(i, 1, k, m) = static_cast<double>(drydp_ait_ins((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c70), std::string(fldname_drydp_acc_ins))) {
      { const int _e81 = seg_len;
      for (i = 1; i <= _e81; ++i) {
        { const int _e82 = nlayers;
        for (k = 1; k <= _e82; ++k) {
          ntp(i, 1, k, m) = static_cast<double>(drydp_acc_ins((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c70), std::string(fldname_drydp_cor_ins))) {
      { const int _e83 = seg_len;
      for (i = 1; i <= _e83; ++i) {
        { const int _e84 = nlayers;
        for (k = 1; k <= _e84; ++k) {
          ntp(i, 1, k, m) = static_cast<double>(drydp_cor_ins((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c70), std::string(fldname_wetdp_ait_sol))) {
      { const int _e85 = seg_len;
      for (i = 1; i <= _e85; ++i) {
        { const int _e86 = nlayers;
        for (k = 1; k <= _e86; ++k) {
          ntp(i, 1, k, m) = static_cast<double>(wetdp_ait_sol((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c70), std::string(fldname_wetdp_acc_sol))) {
      { const int _e87 = seg_len;
      for (i = 1; i <= _e87; ++i) {
        { const int _e88 = nlayers;
        for (k = 1; k <= _e88; ++k) {
          ntp(i, 1, k, m) = static_cast<double>(wetdp_acc_sol((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c70), std::string(fldname_wetdp_cor_sol))) {
      { const int _e89 = seg_len;
      for (i = 1; i <= _e89; ++i) {
        { const int _e90 = nlayers;
        for (k = 1; k <= _e90; ++k) {
          ntp(i, 1, k, m) = static_cast<double>(wetdp_cor_sol((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c70), std::string(fldname_rhopar_ait_sol))) {
      { const int _e91 = seg_len;
      for (i = 1; i <= _e91; ++i) {
        { const int _e92 = nlayers;
        for (k = 1; k <= _e92; ++k) {
          ntp(i, 1, k, m) = static_cast<double>(rhopar_ait_sol((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c70), std::string(fldname_rhopar_acc_sol))) {
      { const int _e93 = seg_len;
      for (i = 1; i <= _e93; ++i) {
        { const int _e94 = nlayers;
        for (k = 1; k <= _e94; ++k) {
          ntp(i, 1, k, m) = static_cast<double>(rhopar_acc_sol((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c70), std::string(fldname_rhopar_cor_sol))) {
      { const int _e95 = seg_len;
      for (i = 1; i <= _e95; ++i) {
        { const int _e96 = nlayers;
        for (k = 1; k <= _e96; ++k) {
          ntp(i, 1, k, m) = static_cast<double>(rhopar_cor_sol((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c70), std::string(fldname_rhopar_ait_ins))) {
      { const int _e97 = seg_len;
      for (i = 1; i <= _e97; ++i) {
        { const int _e98 = nlayers;
        for (k = 1; k <= _e98; ++k) {
          ntp(i, 1, k, m) = static_cast<double>(rhopar_ait_ins((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c70), std::string(fldname_rhopar_acc_ins))) {
      { const int _e99 = seg_len;
      for (i = 1; i <= _e99; ++i) {
        { const int _e100 = nlayers;
        for (k = 1; k <= _e100; ++k) {
          ntp(i, 1, k, m) = static_cast<double>(rhopar_acc_ins((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c70), std::string(fldname_rhopar_cor_ins))) {
      { const int _e101 = seg_len;
      for (i = 1; i <= _e101; ++i) {
        { const int _e102 = nlayers;
        for (k = 1; k <= _e102; ++k) {
          ntp(i, 1, k, m) = static_cast<double>(rhopar_cor_ins((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c70), std::string(fldname_pvol_su_ait_sol))) {
      { const int _e103 = seg_len;
      for (i = 1; i <= _e103; ++i) {
        { const int _e104 = nlayers;
        for (k = 1; k <= _e104; ++k) {
          ntp(i, 1, k, m) = static_cast<double>(pvol_su_ait_sol((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c70), std::string(fldname_pvol_bc_ait_sol))) {
      { const int _e105 = seg_len;
      for (i = 1; i <= _e105; ++i) {
        { const int _e106 = nlayers;
        for (k = 1; k <= _e106; ++k) {
          ntp(i, 1, k, m) = static_cast<double>(pvol_bc_ait_sol((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c70), std::string(fldname_pvol_om_ait_sol))) {
      { const int _e107 = seg_len;
      for (i = 1; i <= _e107; ++i) {
        { const int _e108 = nlayers;
        for (k = 1; k <= _e108; ++k) {
          ntp(i, 1, k, m) = static_cast<double>(pvol_om_ait_sol((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c70), std::string(fldname_pvol_wat_ait_sol))) {
      { const int _e109 = seg_len;
      for (i = 1; i <= _e109; ++i) {
        { const int _e110 = nlayers;
        for (k = 1; k <= _e110; ++k) {
          ntp(i, 1, k, m) = static_cast<double>(pvol_wat_ait_sol((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c70), std::string(fldname_pvol_su_acc_sol))) {
      { const int _e111 = seg_len;
      for (i = 1; i <= _e111; ++i) {
        { const int _e112 = nlayers;
        for (k = 1; k <= _e112; ++k) {
          ntp(i, 1, k, m) = static_cast<double>(pvol_su_acc_sol((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c70), std::string(fldname_pvol_bc_acc_sol))) {
      { const int _e113 = seg_len;
      for (i = 1; i <= _e113; ++i) {
        { const int _e114 = nlayers;
        for (k = 1; k <= _e114; ++k) {
          ntp(i, 1, k, m) = static_cast<double>(pvol_bc_acc_sol((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c70), std::string(fldname_pvol_om_acc_sol))) {
      { const int _e115 = seg_len;
      for (i = 1; i <= _e115; ++i) {
        { const int _e116 = nlayers;
        for (k = 1; k <= _e116; ++k) {
          ntp(i, 1, k, m) = static_cast<double>(pvol_om_acc_sol((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c70), std::string(fldname_pvol_ss_acc_sol))) {
      { const int _e117 = seg_len;
      for (i = 1; i <= _e117; ++i) {
        { const int _e118 = nlayers;
        for (k = 1; k <= _e118; ++k) {
          ntp(i, 1, k, m) = static_cast<double>(pvol_ss_acc_sol((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c70), std::string(fldname_pvol_du_acc_sol))) {
      { const int _e119 = seg_len;
      for (i = 1; i <= _e119; ++i) {
        { const int _e120 = nlayers;
        for (k = 1; k <= _e120; ++k) {
          ntp(i, 1, k, m) = 0.0;
        } }
      } }
    }
    else if (fstreq(std::string(_c70), std::string(fldname_pvol_wat_acc_sol))) {
      { const int _e121 = seg_len;
      for (i = 1; i <= _e121; ++i) {
        { const int _e122 = nlayers;
        for (k = 1; k <= _e122; ++k) {
          ntp(i, 1, k, m) = static_cast<double>(pvol_wat_acc_sol((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c70), std::string(fldname_pvol_su_cor_sol))) {
      { const int _e123 = seg_len;
      for (i = 1; i <= _e123; ++i) {
        { const int _e124 = nlayers;
        for (k = 1; k <= _e124; ++k) {
          ntp(i, 1, k, m) = static_cast<double>(pvol_su_cor_sol((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c70), std::string(fldname_pvol_bc_cor_sol))) {
      { const int _e125 = seg_len;
      for (i = 1; i <= _e125; ++i) {
        { const int _e126 = nlayers;
        for (k = 1; k <= _e126; ++k) {
          ntp(i, 1, k, m) = static_cast<double>(pvol_bc_cor_sol((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c70), std::string(fldname_pvol_om_cor_sol))) {
      { const int _e127 = seg_len;
      for (i = 1; i <= _e127; ++i) {
        { const int _e128 = nlayers;
        for (k = 1; k <= _e128; ++k) {
          ntp(i, 1, k, m) = static_cast<double>(pvol_om_cor_sol((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c70), std::string(fldname_pvol_ss_cor_sol))) {
      { const int _e129 = seg_len;
      for (i = 1; i <= _e129; ++i) {
        { const int _e130 = nlayers;
        for (k = 1; k <= _e130; ++k) {
          ntp(i, 1, k, m) = static_cast<double>(pvol_ss_cor_sol((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c70), std::string(fldname_pvol_du_cor_sol))) {
      { const int _e131 = seg_len;
      for (i = 1; i <= _e131; ++i) {
        { const int _e132 = nlayers;
        for (k = 1; k <= _e132; ++k) {
          ntp(i, 1, k, m) = 0.0;
        } }
      } }
    }
    else if (fstreq(std::string(_c70), std::string(fldname_pvol_wat_cor_sol))) {
      { const int _e133 = seg_len;
      for (i = 1; i <= _e133; ++i) {
        { const int _e134 = nlayers;
        for (k = 1; k <= _e134; ++k) {
          ntp(i, 1, k, m) = static_cast<double>(pvol_wat_cor_sol((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c70), std::string(fldname_pvol_bc_ait_ins))) {
      { const int _e135 = seg_len;
      for (i = 1; i <= _e135; ++i) {
        { const int _e136 = nlayers;
        for (k = 1; k <= _e136; ++k) {
          ntp(i, 1, k, m) = static_cast<double>(pvol_bc_ait_ins((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c70), std::string(fldname_pvol_om_ait_ins))) {
      { const int _e137 = seg_len;
      for (i = 1; i <= _e137; ++i) {
        { const int _e138 = nlayers;
        for (k = 1; k <= _e138; ++k) {
          ntp(i, 1, k, m) = static_cast<double>(pvol_om_ait_ins((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c70), std::string(fldname_pvol_du_acc_ins))) {
      { const int _e139 = seg_len;
      for (i = 1; i <= _e139; ++i) {
        { const int _e140 = nlayers;
        for (k = 1; k <= _e140; ++k) {
          ntp(i, 1, k, m) = static_cast<double>(pvol_du_acc_ins((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c70), std::string(fldname_pvol_du_cor_ins))) {
      { const int _e141 = seg_len;
      for (i = 1; i <= _e141; ++i) {
        { const int _e142 = nlayers;
        for (k = 1; k <= _e142; ++k) {
          ntp(i, 1, k, m) = static_cast<double>(pvol_du_cor_ins((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c70), std::string(fldname_no2))) {
      { const int _e297f = seg_len;
      for (i = 1; i <= _e297f; ++i) {
        { const int _e298f = nlayers;
        for (k = 1; k <= _e298f; ++k) {
          ntp(i, 1, k, m) = static_cast<double>(no2((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c70), std::string(fldname_hcl))) {
      { const int _e299f = seg_len;
      for (i = 1; i <= _e299f; ++i) {
        { const int _e300f = nlayers;
        for (k = 1; k <= _e300f; ++k) {
          ntp(i, 1, k, m) = static_cast<double>(hcl((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c70), std::string(fldname_bro))) {
      { const int _e301f = seg_len;
      for (i = 1; i <= _e301f; ++i) {
        { const int _e302f = nlayers;
        for (k = 1; k <= _e302f; ++k) {
          ntp(i, 1, k, m) = static_cast<double>(bro((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c70), std::string(fldname_o1d))) {
      { const int _e303f = seg_len;
      for (i = 1; i <= _e303f; ++i) {
        { const int _e304f = nlayers;
        for (k = 1; k <= _e304f; ++k) {
          ntp(i, 1, k, m) = static_cast<double>(o1d((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c70), std::string(fldname_meoo))) {
      throw std::runtime_error("aerosol_ukca_code: lines 2843-2848 not ported (not run in the BOMEX reference)");
    }
    else if (fstreq(std::string(_c70), std::string(fldname_meco3))) {
      throw std::runtime_error("aerosol_ukca_code: lines 2850-2855 not ported (not run in the BOMEX reference)");
    }
    else if (fstreq(std::string(_c70), std::string(fldname_etoo))) {
      throw std::runtime_error("aerosol_ukca_code: lines 2857-2862 not ported (not run in the BOMEX reference)");
    }
    else if (fstreq(std::string(_c70), std::string(fldname_iso2))) {
      throw std::runtime_error("aerosol_ukca_code: lines 2864-2869 not ported (not run in the BOMEX reference)");
    }
    else if (fstreq(std::string(_c70), std::string(fldname_n_proo))) {
      throw std::runtime_error("aerosol_ukca_code: lines 2871-2876 not ported (not run in the BOMEX reference)");
    }
    else if (fstreq(std::string(_c70), std::string(fldname_i_proo))) {
      throw std::runtime_error("aerosol_ukca_code: lines 2878-2883 not ported (not run in the BOMEX reference)");
    }
    else if (fstreq(std::string(_c70), std::string(fldname_etco3))) {
      throw std::runtime_error("aerosol_ukca_code: lines 2885-2890 not ported (not run in the BOMEX reference)");
    }
    else if (fstreq(std::string(_c70), std::string(fldname_mecoch2oo))) {
      throw std::runtime_error("aerosol_ukca_code: lines 2892-2897 not ported (not run in the BOMEX reference)");
    }
    else if (fstreq(std::string(_c70), std::string(fldname_macro2))) {
      throw std::runtime_error("aerosol_ukca_code: lines 2899-2904 not ported (not run in the BOMEX reference)");
    }
    else {
    }
    }
  } }
  { const int _e143 = seg_len;
  for (i = 1; i <= _e143; ++i) {
    { const int _e144 = nlayers;
    for (k = 0; k <= _e144; ++k) {
      r_theta_levels(i, 1, k) = (static_cast<double>(height_wth((map_wth(1, i) + k))) + planet_radius);
    } }
  } }
  { const int _e145 = seg_len;
  for (i = 1; i <= _e145; ++i) {
    { const int _e146 = nlayers;
    for (k = 1; k <= _e146; ++k) {
      r_rho_levels(i, 1, k) = (static_cast<double>(height_w3(((map_w3(1, i) + k) - 1))) + planet_radius);
    } }
  } }
  l_req_p_theta_lev = false;
  l_req_rel_humid = false;
  l_req_rel_humid_clear_sky = false;
  l_req_svp = false;
  l_req_grid_vol = false;
  { const int _e147 = env_names_fullht_real.size();
  for (m = 1; m <= _e147; ++m) {
    { const auto _c148 = env_names_fullht_real(m);
    if (fstreq(std::string(_c148), std::string(fldname_p_theta_lev))) {
      l_req_p_theta_lev = true;
    }
    else if (fstreq(std::string(_c148), std::string(fldname_rel_humid))) {
      l_req_rel_humid = true;
    }
    else if (fstreq(std::string(_c148), std::string(fldname_rel_humid_clear_sky))) {
      l_req_rel_humid_clear_sky = true;
    }
    else if (fstreq(std::string(_c148), std::string(fldname_svp))) {
      l_req_svp = true;
    }
    else if (fstreq(std::string(_c148), std::string(fldname_grid_volume)) || fstreq(std::string(_c148), std::string(fldname_grid_airmass))) {
      l_req_grid_vol = true;
    }
    }
  } }
  if (l_req_grid_vol) {
    { const int _e311 = seg_len;
    for (i = 1; i <= _e311; ++i) {
      grid_volume(i, 1, 1) = static_cast<double>((detj_shifted((map_wth(1, i) + 1)) + detj_shifted((map_wth(1, i) + 0))));
      { const int _e312 = nlayers;
      for (k = 2; k <= _e312; ++k) {
        grid_volume(i, 1, k) = static_cast<double>(detj_shifted((map_wth(1, i) + k)));
      } }
    } }
  }
  if ((((l_req_p_theta_lev || l_req_rel_humid) || l_req_rel_humid_clear_sky) || l_req_svp)) {
    p_theta_lev = A3<double>(1, seg_len, 1, 1, 1, nlayers);
    { const int _e149 = seg_len;
    for (i = 1; i <= _e149; ++i) {
      { const int _e150 = nlayers;
      for (k = 1; k <= _e150; ++k) {
        p_theta_lev(i, 1, k) = (p_zero * frpow(static_cast<double>(exner_in_wth((map_wth(1, i) + k))), ((1.0 / kappa))));
      } }
    } }
  }
  if (((l_req_rel_humid || l_req_rel_humid_clear_sky) || l_req_svp)) {
    t_theta_lev = A3<double>(1, seg_len, 1, 1, 1, nlayers);
    { const int _e151 = seg_len;
    for (i = 1; i <= _e151; ++i) {
      { const int _e152 = nlayers;
      for (k = 1; k <= _e152; ++k) {
        t_theta_lev(i, 1, k) = (static_cast<double>(exner_in_wth((map_wth(1, i) + k))) * static_cast<double>(theta_wth((map_wth(1, i) + k))));
      } }
    } }
    m_v_n_um = A3<double>(1, seg_len, 1, 1, 1, nlayers);
    { const int _e153 = seg_len;
    for (i = 1; i <= _e153; ++i) {
      { const int _e154 = nlayers;
      for (k = 1; k <= _e154; ++k) {
        m_v_n_um(i, 1, k) = static_cast<double>(m_v_n((map_wth(1, i) + k)));
      } }
    } }
    m_cf_n_um = A3<double>(1, seg_len, 1, 1, 1, nlayers);
    { const int _e155 = seg_len;
    for (i = 1; i <= _e155; ++i) {
      { const int _e156 = nlayers;
      for (k = 1; k <= _e156; ++k) {
        m_cf_n_um(i, 1, k) = static_cast<double>(m_cf_n((map_wth(1, i) + k)));
      } }
    } }
    if (l_req_rel_humid_clear_sky) {
      cf_liq_um = A3<double>(1, seg_len, 1, 1, 1, nlayers);
      { const int _e157 = seg_len;
      for (i = 1; i <= _e157; ++i) {
        { const int _e158 = nlayers;
        for (k = 1; k <= _e158; ++k) {
          cf_liq_um(i, 1, k) = static_cast<double>(cf_liq((map_wth(1, i) + k)));
        } }
      } }
      cf_bulk_um = A3<double>(1, seg_len, 1, 1, 1, nlayers);
      { const int _e159 = seg_len;
      for (i = 1; i <= _e159; ++i) {
        { const int _e160 = nlayers;
        for (k = 1; k <= _e160; ++k) {
          cf_bulk_um(i, 1, k) = static_cast<double>(cf_bulk((map_wth(1, i) + k)));
        } }
      } }
    }
    if (l_req_rel_humid) {
      rel_humid = A3<double>(1, seg_len, 1, 1, 1, nlayers);
    }
    if (l_req_rel_humid_clear_sky) {
      rel_humid_clear_sky = A3<double>(1, seg_len, 1, 1, 1, nlayers);
    }
    if (l_req_svp) {
      svp = A3<double>(1, seg_len, 1, 1, 1, nlayers);
    }
    atmos_ukca_humidity(seg_len, 1, nlayers, l_req_rel_humid, l_req_rel_humid_clear_sky, l_req_svp, ptr(t_theta_lev), ptr(p_theta_lev), ptr(m_v_n_um), m_cf_n_um, cf_liq_um, cf_bulk_um, rel_humid, rel_humid_clear_sky, svp);
    t_theta_lev = decltype(t_theta_lev)();
    cf_bulk_um = decltype(cf_bulk_um)();
    cf_liq_um = decltype(cf_liq_um)();
    m_cf_n_um = decltype(m_cf_n_um)();
    m_v_n_um = decltype(m_v_n_um)();
  }
  for (int _i161 = 1; _i161 <= seg_len; ++_i161)
    frac_land(_i161) = 0.0;
  { const int _e162 = seg_len;
  for (i = 1; i <= _e162; ++i) {
    { const int _e163 = n_land_tile;
    for (m = 1; m <= _e163; ++m) {
      frac_land(i) = (frac_land(i) + static_cast<double>(tile_fraction(((map_tile(1, i) + m) - 1))));
    } }
  } }
  l_land_any = false;
  n_land_pts = 0;
  { const int _e164 = seg_len;
  for (i = 1; i <= _e164; ++i) {
    if ((frac_land(i) > 0.0)) {
      l_land_any = true;
      n_land_pts = (n_land_pts + 1);
      land_sea_mask(i, 1) = true;
    } else {
      land_sea_mask(i, 1) = false;
    }
  } }
  z0_surft = A2<double>(1, n_land_pts, 1, n_land_tile);
  lai_pft = A2<double>(1, n_land_pts, 1, npft);
  canht_pft = A2<double>(1, n_land_pts, 1, npft);
  l_tile_active = A2<lg>(1, n_land_pts, 1, n_land_tile);
  z0m_soil_gb = A1<double>(1, n_land_pts);
  catch_snow_surft = A2<double>(1, n_land_pts, 1, n_land_tile);
  catch_surft = A2<double>(1, n_land_pts, 1, n_land_tile);
  z0h_bare_surft = A2<double>(1, n_land_pts, 1, n_land_tile);
  ancil_info_alloc(n_land_pts, t_i_length, t_j_length, nice, nsoilt, ntype, ainfo_data);
  ancil_info_assoc(ainfo, ainfo_data);
  urban_param_alloc(n_land_pts, l_urban2t, l_moruses, urban_param_data);
  urban_param_assoc(urban_param, urban_param_data);
  k = 0;
  for (int _i165 = ainfo.land_index.lb(1); _i165 <= ainfo.land_index.ub(1); ++_i165)
    ainfo.land_index(_i165) = 0;
  { const int _e166 = seg_len;
  for (i = 1; i <= _e166; ++i) {
    if ((frac_land(i) > 0.0)) {
      k = (k + 1);
      ainfo.land_index(k) = i;
    }
  } }
  if (l_land_any) {
    { const int _e167 = n_land_pts;
    for (i = 1; i <= _e167; ++i) {
      { const int _e168 = n_land_tile;
      for (m = 1; m <= _e168; ++m) {
        ainfo.frac_surft(i, m) = (static_cast<double>(tile_fraction(((map_tile(1, ainfo.land_index(i)) + m) - 1))) / frac_land(ainfo.land_index(i)));
      } }
    } }
    tilepts(n_land_pts, ptr(ainfo.frac_surft), ptr(ainfo.surft_pts), ptr(ainfo.surft_index), ptr(ainfo.l_lice_point), ptr(ainfo.l_lice_surft));
    { const int _e169 = n_land_pts;
    for (i = 1; i <= _e169; ++i) {
      { const int _e170 = npft;
      for (m = 1; m <= _e170; ++m) {
        lai_pft(i, m) = static_cast<double>(leaf_area_index(((map_pft(1, ainfo.land_index(i)) + m) - 1)));
        canht_pft(i, m) = static_cast<double>(canopy_height(((map_pft(1, ainfo.land_index(i)) + m) - 1)));
      } }
    } }
    { const int _e171 = n_land_pts;
    for (i = 1; i <= _e171; ++i) {
      z0m_soil_gb(i) = static_cast<double>(soil_roughness(map_2d(1, ainfo.land_index(i))));
    } }
    if (l_urban2t) {
      throw std::runtime_error("aerosol_ukca_code: lines 3148-3151 not ported (not run in the BOMEX reference)");
    }
    sparm(n_land_pts, n_land_tile, ptr(ainfo.surft_pts), ptr(ainfo.surft_index), ptr(ainfo.frac_surft), ptr(canht_pft), ptr(lai_pft), ptr(z0m_soil_gb), ptr(catch_snow_surft), ptr(catch_surft), ptr(z0_surft), ptr(z0h_bare_surft), ptr(urban_param.ztm_gb));
  }
  urban_param_nullify(urban_param);
  urban_param_dealloc(urban_param_data);
  m_fields = env_names_scalar_real.size();
  environ_scalar_real = A1<double>(1, m_fields);
  { const int _e172 = m_fields;
  for (m = 1; m <= _e172; ++m) {
    { const auto _c173 = env_names_scalar_real(m);
    if (fstreq(std::string(_c173), std::string(fldname_sin_declination))) {
      environ_scalar_real(m) = static_cast<double>(sin_stellar_declination_rts(map_2d(1, 1)));
    }
    else if (fstreq(std::string(_c173), std::string(fldname_equation_of_time))) {
      environ_scalar_real(m) = static_cast<double>(stellar_eqn_of_time_rts(map_2d(1, 1)));
    }
    else if (fstreq(std::string(_c173), std::string(fldname_atmos_ccl4))) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_ccl4);
    }
    else if (fstreq(std::string(_c173), std::string(fldname_atmos_cfc113))) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_cfc113);
    }
    else if (fstreq(std::string(_c173), std::string(fldname_atmos_cfc114))) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_cfc114);
    }
    else if (fstreq(std::string(_c173), std::string(fldname_atmos_cfc115))) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_cfc115);
    }
    else if (fstreq(std::string(_c173), std::string(fldname_atmos_cfc11))) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_cfc11);
    }
    else if (fstreq(std::string(_c173), std::string(fldname_atmos_cfc12))) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_cfc12);
    }
    else if (fstreq(std::string(_c173), std::string(fldname_atmos_ch2br2))) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_ch2br2);
    }
    else if (fstreq(std::string(_c173), std::string(fldname_atmos_chbr3))) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_chbr3);
    }
    else if (fstreq(std::string(_c173), std::string(fldname_atmos_ch4))) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_ch4);
    }
    else if (fstreq(std::string(_c173), std::string(fldname_atmos_co2))) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_co2);
    }
    else if (fstreq(std::string(_c173), std::string(fldname_atmos_csul))) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_csul);
    }
    else if (fstreq(std::string(_c173), std::string(fldname_atmos_h1202))) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_h1202);
    }
    else if (fstreq(std::string(_c173), std::string(fldname_atmos_h1211))) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_h1211);
    }
    else if (fstreq(std::string(_c173), std::string(fldname_atmos_h1301))) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_h1301);
    }
    else if (fstreq(std::string(_c173), std::string(fldname_atmos_h2))) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_h2);
    }
    else if (fstreq(std::string(_c173), std::string(fldname_atmos_h2402))) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_h2402);
    }
    else if (fstreq(std::string(_c173), std::string(fldname_atmos_hfc125))) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_hfc125);
    }
    else if (fstreq(std::string(_c173), std::string(fldname_atmos_hfc134a))) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_hfc134a);
    }
    else if (fstreq(std::string(_c173), std::string(fldname_atmos_hcfc141b))) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_hcfc141b);
    }
    else if (fstreq(std::string(_c173), std::string(fldname_atmos_hcfc142b))) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_hcfc142b);
    }
    else if (fstreq(std::string(_c173), std::string(fldname_atmos_hcfc22))) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_hcfc22);
    }
    else if (fstreq(std::string(_c173), std::string(fldname_atmos_mebr))) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_mebr);
    }
    else if (fstreq(std::string(_c173), std::string(fldname_atmos_meccl3))) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_meccl3);
    }
    else if (fstreq(std::string(_c173), std::string(fldname_atmos_mecl))) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_mecl);
    }
    else if (fstreq(std::string(_c173), std::string(fldname_atmos_n2))) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_n2);
    }
    else if (fstreq(std::string(_c173), std::string(fldname_atmos_n2o))) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_n2o);
    }
    else if (fstreq(std::string(_c173), std::string(fldname_atmos_o2))) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_o2);
    }
    else {
    }
    }
  } }
  m_fields = env_names_flat_integer.size();
  environ_flat_integer = A3<int>(1, seg_len, 1, 1, 1, m_fields);
  { const int _e174 = m_fields;
  for (m = 1; m <= _e174; ++m) {
    { const auto _c175 = env_names_flat_integer(m);
    if (fstreq(std::string(_c175), std::string(fldname_kent))) {
      { const int _e176 = seg_len;
      for (i = 1; i <= _e176; ++i) {
        environ_flat_integer(i, 1, m) = static_cast<int>(level_ent(map_2d(1, i)));
      } }
    }
    else if (fstreq(std::string(_c175), std::string(fldname_kent_dsc))) {
      { const int _e177 = seg_len;
      for (i = 1; i <= _e177; ++i) {
        environ_flat_integer(i, 1, m) = static_cast<int>(level_ent_dsc(map_2d(1, i)));
      } }
    }
    else if (fstreq(std::string(_c175), std::string(fldname_cv_base))) {
      { const int _e178 = seg_len;
      for (i = 1; i <= _e178; ++i) {
        environ_flat_integer(i, 1, m) = static_cast<int>(conv_cloud_base(map_2d(1, i)));
      } }
    }
    else if (fstreq(std::string(_c175), std::string(fldname_cv_top))) {
      { const int _e179 = seg_len;
      for (i = 1; i <= _e179; ++i) {
        environ_flat_integer(i, 1, m) = static_cast<int>(conv_cloud_top(map_2d(1, i)));
      } }
    }
    else {
    }
    }
  } }
  m_fields = env_names_flat_real.size();
  environ_flat_real = A3<double>(1, seg_len, 1, 1, 1, m_fields);
  { const int _e180 = m_fields;
  for (m = 1; m <= _e180; ++m) {
    { const auto _c181 = env_names_flat_real(m);
    if (fstreq(std::string(_c181), std::string(fldname_latitude))) {
      { const int _e182 = seg_len;
      for (i = 1; i <= _e182; ++i) {
        environ_flat_real(i, 1, m) = static_cast<double>((radians_to_degrees * latitude(map_2d(1, i))));
      } }
    }
    else if (fstreq(std::string(_c181), std::string(fldname_longitude))) {
      { const int _e183 = seg_len;
      for (i = 1; i <= _e183; ++i) {
        environ_flat_real(i, 1, m) = static_cast<double>((radians_to_degrees * longitude(map_2d(1, i))));
        if ((environ_flat_real(i, 1, m) < 0.0)) {
          environ_flat_real(i, 1, m) = (environ_flat_real(i, 1, m) + 360.0);
        }
      } }
    }
    else if (fstreq(std::string(_c181), std::string(fldname_sin_latitude))) {
      { const int _e184 = seg_len;
      for (i = 1; i <= _e184; ++i) {
        environ_flat_real(i, 1, m) = static_cast<double>(std::sin(latitude(map_2d(1, i))));
      } }
    }
    else if (fstreq(std::string(_c181), std::string(fldname_cos_latitude))) {
      { const int _e185 = seg_len;
      for (i = 1; i <= _e185; ++i) {
        environ_flat_real(i, 1, m) = static_cast<double>(std::cos(latitude(map_2d(1, i))));
      } }
    }
    else if (fstreq(std::string(_c181), std::string(fldname_tan_latitude))) {
      { const int _e186 = seg_len;
      for (i = 1; i <= _e186; ++i) {
        environ_flat_real(i, 1, m) = static_cast<double>(std::tan(latitude(map_2d(1, i))));
      } }
    }
    else if (fstreq(std::string(_c181), std::string(fldname_frac_seaice))) {
      for (int _i187 = 1; _i187 <= seg_len; ++_i187)
        frac_sea(_i187) = 0.0;
      { const int _e188 = seg_len;
      for (i = 1; i <= _e188; ++i) {
        frac_sea(i) = (1.0 - frac_land(i));
      } }
      for (int _i189 = 1; _i189 <= seg_len; ++_i189)
        frac_seaice(_i189) = 0.0;
      { const int _e190 = seg_len;
      for (i = 1; i <= _e190; ++i) {
        if ((frac_sea(i) > 0.0)) {
          { const int _e191 = ((first_sea_ice_tile + n_sea_ice_tile) - 1);
          for (j = first_sea_ice_tile; j <= _e191; ++j) {
            frac_seaice(i) = (frac_seaice(i) + (static_cast<double>(tile_fraction(((map_tile(1, i) + j) - 1))) / frac_sea(i)));
          } }
        }
      } }
      { const int _e192 = seg_len;
      for (i = 1; i <= _e192; ++i) {
        environ_flat_real(i, 1, m) = frac_seaice(i);
      } }
    }
    else if (fstreq(std::string(_c181), std::string(fldname_tstar))) {
      for (int _i193 = 1; _i193 <= seg_len; ++_i193)
        meanval(_i193) = 0.0;
      { const int _e194 = seg_len;
      for (i = 1; i <= _e194; ++i) {
        { const int _e195 = n_surf_tile;
        for (j = 1; j <= _e195; ++j) {
          meanval(i) = (meanval(i) + ((static_cast<double>(tile_fraction(((map_tile(1, i) + j) - 1))) * static_cast<double>(tile_temperature(((map_tile(1, i) + j) - 1))))));
        } }
      } }
      { const int _e196 = seg_len;
      for (i = 1; i <= _e196; ++i) {
        environ_flat_real(i, 1, m) = meanval(i);
      } }
    }
    else if (fstreq(std::string(_c181), std::string(fldname_pstar))) {
      { const int _e197 = seg_len;
      for (i = 1; i <= _e197; ++i) {
        environ_flat_real(i, 1, m) = (p_zero * frpow(static_cast<double>(exner_in_wth((map_wth(1, i) + 0))), ((1.0 / kappa))));
      } }
    }
    else if (fstreq(std::string(_c181), std::string(fldname_rough_length))) {
      { const int _e198 = seg_len;
      for (i = 1; i <= _e198; ++i) {
        environ_flat_real(i, 1, m) = static_cast<double>(z0m(map_2d(1, i)));
      } }
    }
    else if (fstreq(std::string(_c181), std::string(fldname_ustar))) {
      { const int _e199 = seg_len;
      for (i = 1; i <= _e199; ++i) {
        environ_flat_real(i, 1, m) = static_cast<double>(ustar(map_2d(1, i)));
      } }
    }
    else if (fstreq(std::string(_c181), std::string(fldname_surf_hf))) {
      for (int _i200 = 1; _i200 <= seg_len; ++_i200)
        meanval(_i200) = 0.0;
      { const int _e201 = seg_len;
      for (i = 1; i <= _e201; ++i) {
        { const int _e202 = n_surf_tile;
        for (j = 1; j <= _e202; ++j) {
          meanval(i) = (meanval(i) + ((static_cast<double>(tile_fraction(((map_tile(1, i) + j) - 1))) * static_cast<double>(tile_heat_flux(((map_tile(1, i) + j) - 1))))));
        } }
      } }
      { const int _e203 = seg_len;
      for (i = 1; i <= _e203; ++i) {
        environ_flat_real(i, 1, m) = meanval(i);
      } }
    }
    else if (fstreq(std::string(_c181), std::string(fldname_zbl))) {
      { const int _e204 = seg_len;
      for (i = 1; i <= _e204; ++i) {
        environ_flat_real(i, 1, m) = static_cast<double>(zh(map_2d(1, i)));
      } }
    }
    else if (fstreq(std::string(_c181), std::string(fldname_u_scalar_10m))) {
      { const int _e205 = seg_len;
      for (i = 1; i <= _e205; ++i) {
        environ_flat_real(i, 1, m) = static_cast<double>(wspd10m(map_2d(1, i)));
      } }
    }
    else if (fstreq(std::string(_c181), std::string(fldname_chloro_sea))) {
      { const int _e206 = seg_len;
      for (i = 1; i <= _e206; ++i) {
        environ_flat_real(i, 1, m) = static_cast<double>(chloro_sea(map_2d(1, i)));
      } }
    }
    else if (fstreq(std::string(_c181), std::string(fldname_dms_sea_conc))) {
      { const int _e207 = seg_len;
      for (i = 1; i <= _e207; ++i) {
        environ_flat_real(i, 1, m) = fmax2(static_cast<double>(dms_conc_ocean(map_2d(1, i))), 0.0);
      } }
    }
    else if (fstreq(std::string(_c181), std::string(fldname_dust_flux_div1))) {
      { const int _e208 = seg_len;
      for (i = 1; i <= _e208; ++i) {
        environ_flat_real(i, 1, m) = static_cast<double>(dust_flux((map_dust(1, i) + 0)));
      } }
    }
    else if (fstreq(std::string(_c181), std::string(fldname_dust_flux_div2))) {
      { const int _e209 = seg_len;
      for (i = 1; i <= _e209; ++i) {
        environ_flat_real(i, 1, m) = static_cast<double>(dust_flux((map_dust(1, i) + 1)));
      } }
    }
    else if (fstreq(std::string(_c181), std::string(fldname_dust_flux_div3))) {
      { const int _e210 = seg_len;
      for (i = 1; i <= _e210; ++i) {
        environ_flat_real(i, 1, m) = static_cast<double>(dust_flux((map_dust(1, i) + 2)));
      } }
    }
    else if (fstreq(std::string(_c181), std::string(fldname_dust_flux_div4))) {
      { const int _e211 = seg_len;
      for (i = 1; i <= _e211; ++i) {
        environ_flat_real(i, 1, m) = static_cast<double>(dust_flux((map_dust(1, i) + 3)));
      } }
    }
    else if (fstreq(std::string(_c181), std::string(fldname_dust_flux_div5))) {
      { const int _e212 = seg_len;
      for (i = 1; i <= _e212; ++i) {
        environ_flat_real(i, 1, m) = static_cast<double>(dust_flux((map_dust(1, i) + 4)));
      } }
    }
    else if (fstreq(std::string(_c181), std::string(fldname_dust_flux_div6))) {
      { const int _e213 = seg_len;
      for (i = 1; i <= _e213; ++i) {
        environ_flat_real(i, 1, m) = static_cast<double>(dust_flux((map_dust(1, i) + 5)));
      } }
    }
    else if (fstreq(std::string(_c181), std::string(fldname_zhsc))) {
      { const int _e214 = seg_len;
      for (i = 1; i <= _e214; ++i) {
        environ_flat_real(i, 1, m) = static_cast<double>(zhsc(map_2d(1, i)));
      } }
    }
    else if (fstreq(std::string(_c181), std::string(fldname_surf_wetness))) {
      { const int _e215 = seg_len;
      for (i = 1; i <= _e215; ++i) {
        tot_precip = fmax2(0.0, (((ls_rain_3d((map_wth(1, i) + 1)) + ls_snow_3d((map_wth(1, i) + 1))) + conv_rain_3d((map_wth(1, i) + 1))) + conv_snow_3d((map_wth(1, i) + 1))));
        if ((surf_wetness(map_2d(1, i)) < tol)) {
          if ((tot_precip > raincrit)) {
            surf_wetness(map_2d(1, i)) = 1.0;
          }
        } else {
          if ((tot_precip > tol)) {
            if ((tot_precip > raincrit)) {
              surf_wetness(map_2d(1, i)) = 1.0;
            }
          } else {
            surf_wetness(map_2d(1, i)) = fmax2(0.0, (surf_wetness(map_2d(1, i)) - (timestep / ztodry)));
          }
        }
      } }
      { const int _e216 = seg_len;
      for (i = 1; i <= _e216; ++i) {
        environ_flat_real(i, 1, m) = static_cast<double>(surf_wetness(map_2d(1, i)));
      } }
    }
    else if (fstreq(std::string(_c181), std::string(fldname_cv_cloud_lwp))) {
      { const int _e217 = seg_len;
      for (i = 1; i <= _e217; ++i) {
        environ_flat_real(i, 1, m) = static_cast<double>(conv_cloud_lwp(map_2d(1, i)));
      } }
    }
    else if (fstreq(std::string(_c181), std::string(fldname_surf_albedo))) {
      { const int _e218 = seg_len;
      for (i = 1; i <= _e218; ++i) {
        environ_flat_real(i, 1, m) = static_cast<double>(surf_albedo(map_2d(1, i)));
      } }
    }
    else if (fstreq(std::string(_c181), std::string(fldname_grid_surf_area))) {
      { const int _e381f = seg_len;
      for (i = 1; i <= _e381f; ++i) {
        environ_flat_real(i, 1, m) = static_cast<double>(grid_surf_area(map_2d(1, i)));
      } }
    }
    else {
    }
    }
  } }
  m_fields = env_names_flat_logical.size();
  environ_flat_logical = A3<lg>(1, seg_len, 1, 1, 1, m_fields);
  { const int _e219 = m_fields;
  for (m = 1; m <= _e219; ++m) {
    { const auto _c220 = env_names_flat_logical(m);
    if (fstreq(std::string(_c220), std::string(fldname_l_land))) {
      { const int _e221 = seg_len;
      for (i = 1; i <= _e221; ++i) {
        environ_flat_logical(i, 1, m) = land_sea_mask(i, 1);
      } }
    }
    else {
    }
    }
  } }
  m_fields = env_names_flatpft_real.size();
  environ_flatpft_real = A4<double>(1, seg_len, 1, 1, 1, npft, 1, m_fields);
  { const int _e222 = m_fields;
  for (m = 1; m <= _e222; ++m) {
    { const auto _c223 = env_names_flatpft_real(m);
    if (fstreq(std::string(_c223), std::string(fldname_stcon))) {
      if (l_land_any) {
        { const int _e224 = seg_len;
        for (i = 1; i <= _e224; ++i) {
          { const int _e225 = npft;
          for (j = 1; j <= _e225; ++j) {
            environ_flatpft_real(i, 1, j, m) = static_cast<double>(gc_tile(((map_tile(1, i) + j) - 1)));
          } }
        } }
      }
    }
    else {
    }
    }
  } }
  m_fields = env_names_fullht_real.size();
  environ_fullht_real = A4<double>(1, seg_len, 1, 1, 1, nlayers, 1, m_fields);
  { const int _e226 = m_fields;
  for (m = 1; m <= _e226; ++m) {
    { const auto _c227 = env_names_fullht_real(m);
    if (fstreq(std::string(_c227), std::string(fldname_o3_offline))) {
      { const int _e228 = seg_len;
      for (i = 1; i <= _e228; ++i) {
        { const int _e229 = nlayers;
        for (k = 1; k <= _e229; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(o3((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c227), std::string(fldname_no3_offline))) {
      { const int _e230 = seg_len;
      for (i = 1; i <= _e230; ++i) {
        { const int _e231 = nlayers;
        for (k = 1; k <= _e231; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(no3((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c227), std::string(fldname_oh_offline))) {
      { const int _e232 = seg_len;
      for (i = 1; i <= _e232; ++i) {
        { const int _e233 = nlayers;
        for (k = 1; k <= _e233; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(oh((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c227), std::string(fldname_ho2_offline))) {
      { const int _e234 = seg_len;
      for (i = 1; i <= _e234; ++i) {
        { const int _e235 = nlayers;
        for (k = 1; k <= _e235; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(ho2((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c227), std::string(fldname_h2o2_limit))) {
      { const int _e236 = seg_len;
      for (i = 1; i <= _e236; ++i) {
        { const int _e237 = nlayers;
        for (k = 1; k <= _e237; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(h2o2_limit((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c227), std::string(fldname_theta))) {
      { const int _e238 = seg_len;
      for (i = 1; i <= _e238; ++i) {
        { const int _e239 = nlayers;
        for (k = 1; k <= _e239; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(theta_wth((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c227), std::string(fldname_exner_theta_lev))) {
      { const int _e240 = seg_len;
      for (i = 1; i <= _e240; ++i) {
        { const int _e241 = nlayers;
        for (k = 1; k <= _e241; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(exner_in_wth((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c227), std::string(fldname_p_theta_lev))) {
      { const int _e242 = nlayers;
      for (k = 1; k <= _e242; ++k) {
        { const int _e243 = seg_len;
        for (i = 1; i <= _e243; ++i) {
          environ_fullht_real(i, 1, k, m) = p_theta_lev(i, 1, k);
        } }
      } }
    }
    else if (fstreq(std::string(_c227), std::string(fldname_p_rho_lev))) {
      { const int _e244 = seg_len;
      for (i = 1; i <= _e244; ++i) {
        { const int _e245 = nlayers;
        for (k = 1; k <= _e245; ++k) {
          environ_fullht_real(i, 1, k, m) = (p_zero * frpow(static_cast<double>(exner_in_w3(((map_w3(1, i) + k) - 1))), ((1.0 / kappa))));
        } }
      } }
    }
    else if (fstreq(std::string(_c227), std::string(fldname_q))) {
      { const int _e246 = seg_len;
      for (i = 1; i <= _e246; ++i) {
        { const int _e247 = nlayers;
        for (k = 1; k <= _e247; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(m_v_n((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c227), std::string(fldname_qcl))) {
      { const int _e248 = seg_len;
      for (i = 1; i <= _e248; ++i) {
        { const int _e249 = nlayers;
        for (k = 1; k <= _e249; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(m_cl_n((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c227), std::string(fldname_qcf))) {
      { const int _e250 = seg_len;
      for (i = 1; i <= _e250; ++i) {
        { const int _e251 = nlayers;
        for (k = 1; k <= _e251; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(m_cf_n((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c227), std::string(fldname_bulk_cloud_frac))) {
      { const int _e252 = seg_len;
      for (i = 1; i <= _e252; ++i) {
        { const int _e253 = nlayers;
        for (k = 1; k <= _e253; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(cf_bulk((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c227), std::string(fldname_ls_rain3d))) {
      { const int _e254 = seg_len;
      for (i = 1; i <= _e254; ++i) {
        { const int _e255 = nlayers;
        for (k = 1; k <= _e255; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(ls_rain_3d((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c227), std::string(fldname_ls_snow3d))) {
      { const int _e256 = seg_len;
      for (i = 1; i <= _e256; ++i) {
        { const int _e257 = nlayers;
        for (k = 1; k <= _e257; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(ls_snow_3d((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c227), std::string(fldname_conv_rain3d))) {
      { const int _e258 = seg_len;
      for (i = 1; i <= _e258; ++i) {
        { const int _e259 = nlayers;
        for (k = 1; k <= _e259; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(conv_rain_3d((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c227), std::string(fldname_conv_snow3d))) {
      { const int _e260 = seg_len;
      for (i = 1; i <= _e260; ++i) {
        { const int _e261 = nlayers;
        for (k = 1; k <= _e261; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(conv_snow_3d((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c227), std::string(fldname_rho_r2))) {
      { const int _e262 = seg_len;
      for (i = 1; i <= _e262; ++i) {
        { const int _e263 = nlayers;
        for (k = 1; k <= _e263; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(((wetrho_in_w3(((map_w3(1, i) + k) - 1))) * (fipow(r_rho_levels(i, 1, k), 2))));
        } }
      } }
    }
    else if (fstreq(std::string(_c227), std::string(fldname_rel_humid))) {
      { const int _e264 = nlayers;
      for (k = 1; k <= _e264; ++k) {
        { const int _e265 = seg_len;
        for (i = 1; i <= _e265; ++i) {
          environ_fullht_real(i, 1, k, m) = rel_humid(i, 1, k);
        } }
      } }
    }
    else if (fstreq(std::string(_c227), std::string(fldname_rel_humid_clear_sky))) {
      { const int _e266 = nlayers;
      for (k = 1; k <= _e266; ++k) {
        { const int _e267 = seg_len;
        for (i = 1; i <= _e267; ++i) {
          environ_fullht_real(i, 1, k, m) = rel_humid_clear_sky(i, 1, k);
        } }
      } }
    }
    else if (fstreq(std::string(_c227), std::string(fldname_svp))) {
      { const int _e268 = nlayers;
      for (k = 1; k <= _e268; ++k) {
        { const int _e269 = seg_len;
        for (i = 1; i <= _e269; ++i) {
          environ_fullht_real(i, 1, k, m) = svp(i, 1, k);
        } }
      } }
    }
    else if (fstreq(std::string(_c227), std::string(fldname_liq_cloud_frac))) {
      { const int _e270 = seg_len;
      for (i = 1; i <= _e270; ++i) {
        { const int _e271 = nlayers;
        for (k = 1; k <= _e271; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(cf_liq((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c227), std::string(fldname_autoconv))) {
      { const int _e272 = seg_len;
      for (i = 1; i <= _e272; ++i) {
        { const int _e273 = nlayers;
        for (k = 1; k <= _e273; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(autoconv((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c227), std::string(fldname_accretion))) {
      { const int _e274 = seg_len;
      for (i = 1; i <= _e274; ++i) {
        { const int _e275 = nlayers;
        for (k = 1; k <= _e275; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(accretion((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c227), std::string(fldname_rim_cry))) {
      { const int _e276 = seg_len;
      for (i = 1; i <= _e276; ++i) {
        { const int _e277 = nlayers;
        for (k = 1; k <= _e277; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(rim_cry((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c227), std::string(fldname_rim_agg))) {
      { const int _e278 = seg_len;
      for (i = 1; i <= _e278; ++i) {
        { const int _e279 = nlayers;
        for (k = 1; k <= _e279; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(rim_agg((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c227), std::string(fldname_vertvel))) {
      { const int _e280 = seg_len;
      for (i = 1; i <= _e280; ++i) {
        { const int _e281 = nlayers;
        for (k = 1; k <= _e281; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(u3_in_wth((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c227), std::string(fldname_area_cloud_frac))) {
      { const int _e282 = seg_len;
      for (i = 1; i <= _e282; ++i) {
        { const int _e283 = nlayers;
        for (k = 1; k <= _e283; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(area_cloud_frac((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c227), std::string(fldname_conv_cloud_amount))) {
      { const int _e284 = seg_len;
      for (i = 1; i <= _e284; ++i) {
        { const int _e285 = nlayers;
        for (k = 1; k <= _e285; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(conv_cloud_amount((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c227), std::string(fldname_grid_volume))) {
      { const int _e435f = nlayers;
      for (k = 1; k <= _e435f; ++k) {
        { const int _e436f = seg_len;
        for (i = 1; i <= _e436f; ++i) {
          environ_fullht_real(i, 1, k, m) = grid_volume(i, 1, k);
        } }
      } }
    }
    else if (fstreq(std::string(_c227), std::string(fldname_grid_airmass))) {
      { const int _e437f = seg_len;
      for (i = 1; i <= _e437f; ++i) {
        { const int _e438f = nlayers;
        for (k = 1; k <= _e438f; ++k) {
          environ_fullht_real(i, 1, k, m) = (grid_volume(i, 1, k) * static_cast<double>(wetrho_in_wth((map_wth(1, i) + k))));
        } }
      } }
    }
    else {
    }
    }
  } }
  m_fields = env_names_fullht0_real.size();
  environ_fullht0_real = A4<double>(1, seg_len, 1, 1, 0, nlayers, 1, m_fields);
  { const int _e286 = m_fields;
  for (m = 1; m <= _e286; ++m) {
    { const auto _c287 = env_names_fullht0_real(m);
    if (fstreq(std::string(_c287), std::string(fldname_interf_z))) {
      { const int _e288 = seg_len;
      for (i = 1; i <= _e288; ++i) {
        environ_fullht0_real(i, 1, 0, m) = 0.0;
      } }
      { const int _e289 = (nlayers - 1);
      for (k = 1; k <= _e289; ++k) {
        { const int _e290 = seg_len;
        for (i = 1; i <= _e290; ++i) {
          environ_fullht0_real(i, 1, k, m) = (r_rho_levels(i, 1, (k + 1)) - r_theta_levels(i, 1, 0));
        } }
      } }
      { const int _e291 = seg_len;
      for (i = 1; i <= _e291; ++i) {
        environ_fullht0_real(i, 1, nlayers, m) = (r_theta_levels(i, 1, nlayers) - r_theta_levels(i, 1, 0));
      } }
    }
    else {
    }
    }
  } }
  m_fields = env_names_fullhtp1_real.size();
  nlayers_plus_one = (nlayers + 1);
  environ_fullhtp1_real = A4<double>(1, seg_len, 1, 1, 1, nlayers_plus_one, 1, m_fields);
  { const int _e292 = m_fields;
  for (m = 1; m <= _e292; ++m) {
    { const auto _c293 = env_names_fullhtp1_real(m);
    if (fstreq(std::string(_c293), std::string(fldname_exner_rho_lev))) {
      { const int _e294 = seg_len;
      for (i = 1; i <= _e294; ++i) {
        { const int _e295 = nlayers;
        for (k = 1; k <= _e295; ++k) {
          environ_fullhtp1_real(i, 1, k, m) = static_cast<double>(exner_in_w3(((map_w3(1, i) + k) - 1)));
        } }
      } }
      { const int _e296 = seg_len;
      for (i = 1; i <= _e296; ++i) {
        exner_rho_top = static_cast<double>(exner_in_w3(((map_w3(1, i) + nlayers) - 1)));
        exner_theta_top = static_cast<double>(exner_in_wth((map_wth(1, i) + nlayers)));
        environ_fullhtp1_real(i, 1, (nlayers + 1), m) = (exner_rho_top + ((2.0 * ((exner_theta_top - exner_rho_top)))));
      } }
    }
    else {
    }
    }
  } }
  m_fields = env_names_bllev_real.size();
  environ_bllev_real = A4<double>(1, seg_len, 1, 1, 1, bl_levels, 1, m_fields);
  { const int _e297 = m_fields;
  for (m = 1; m <= _e297; ++m) {
    { const auto _c298 = env_names_bllev_real(m);
    if (fstreq(std::string(_c298), std::string(fldname_rhokh_rdz))) {
      { const int _e299 = seg_len;
      for (i = 1; i <= _e299; ++i) {
        { const int _e300 = bl_levels;
        for (k = 2; k <= _e300; ++k) {
          environ_bllev_real(i, 1, k, m) = static_cast<double>((rhokh_bl(((map_w3(1, i) + k) - 1)) * rdz_tq_bl(((map_w3(1, i) + k) - 1))));
        } }
      } }
    }
    else if (fstreq(std::string(_c298), std::string(fldname_dtrdz))) {
      { const int _e301 = seg_len;
      for (i = 1; i <= _e301; ++i) {
        { const int _e302 = bl_levels;
        for (k = 1; k <= _e302; ++k) {
          environ_bllev_real(i, 1, k, m) = static_cast<double>(dtrdz_tq_bl((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c298), std::string(fldname_bl_tke))) {
      { const int _e303 = seg_len;
      for (i = 1; i <= _e303; ++i) {
        { const int _e304 = (bl_levels - 1);
        for (k = 1; k <= _e304; ++k) {
          environ_bllev_real(i, 1, k, m) = static_cast<double>(tke_bl((map_wth(1, i) + k)));
        } }
      } }
    }
    else {
    }
    }
  } }
  m_fields = env_names_entlev_real.size();
  environ_entlev_real = A4<double>(1, seg_len, 1, 1, 1, nlev_ent_tr_mix, 1, m_fields);
  { const int _e305 = m_fields;
  for (m = 1; m <= _e305; ++m) {
    { const auto _c306 = env_names_entlev_real(m);
    if (fstreq(std::string(_c306), std::string(fldname_we_lim))) {
      { const int _e307 = seg_len;
      for (i = 1; i <= _e307; ++i) {
        { const int _e308 = nlev_ent_tr_mix;
        for (k = 1; k <= _e308; ++k) {
          environ_entlev_real(i, 1, k, m) = static_cast<double>(ent_we_lim(((map_ent(1, i) + k) - 1)));
        } }
      } }
    }
    else if (fstreq(std::string(_c306), std::string(fldname_t_frac))) {
      { const int _e309 = seg_len;
      for (i = 1; i <= _e309; ++i) {
        { const int _e310 = nlev_ent_tr_mix;
        for (k = 1; k <= _e310; ++k) {
          environ_entlev_real(i, 1, k, m) = static_cast<double>(ent_t_frac(((map_ent(1, i) + k) - 1)));
        } }
      } }
    }
    else if (fstreq(std::string(_c306), std::string(fldname_zrzi))) {
      { const int _e311 = seg_len;
      for (i = 1; i <= _e311; ++i) {
        { const int _e312 = nlev_ent_tr_mix;
        for (k = 1; k <= _e312; ++k) {
          environ_entlev_real(i, 1, k, m) = static_cast<double>(ent_zrzi(((map_ent(1, i) + k) - 1)));
        } }
      } }
    }
    else if (fstreq(std::string(_c306), std::string(fldname_we_lim_dsc))) {
      { const int _e313 = seg_len;
      for (i = 1; i <= _e313; ++i) {
        { const int _e314 = nlev_ent_tr_mix;
        for (k = 1; k <= _e314; ++k) {
          environ_entlev_real(i, 1, k, m) = static_cast<double>(ent_we_lim_dsc(((map_ent(1, i) + k) - 1)));
        } }
      } }
    }
    else if (fstreq(std::string(_c306), std::string(fldname_t_frac_dsc))) {
      { const int _e315 = seg_len;
      for (i = 1; i <= _e315; ++i) {
        { const int _e316 = nlev_ent_tr_mix;
        for (k = 1; k <= _e316; ++k) {
          environ_entlev_real(i, 1, k, m) = static_cast<double>(ent_t_frac_dsc(((map_ent(1, i) + k) - 1)));
        } }
      } }
    }
    else if (fstreq(std::string(_c306), std::string(fldname_zrzi_dsc))) {
      { const int _e317 = seg_len;
      for (i = 1; i <= _e317; ++i) {
        { const int _e318 = nlev_ent_tr_mix;
        for (k = 1; k <= _e318; ++k) {
          environ_entlev_real(i, 1, k, m) = static_cast<double>(ent_zrzi_dsc(((map_ent(1, i) + k) - 1)));
        } }
      } }
    }
    else {
    }
    }
  } }
  m_fields = env_names_land_real.size();
  environ_land_real = A2<double>(1, n_land_pts, 1, m_fields);
  if (l_land_any) {
    { const int _e319 = m_fields;
    for (m = 1; m <= _e319; ++m) {
      { const auto _c320 = env_names_land_real(m);
      if (fstreq(std::string(_c320), std::string(fldname_frac_land))) {
        { const int _e321 = n_land_pts;
        for (i = 1; i <= _e321; ++i) {
          environ_land_real(i, m) = frac_land(ainfo.land_index(i));
        } }
      }
      else if (fstreq(std::string(_c320), std::string(fldname_soil_moisture_layer1))) {
        { const int _e322 = n_land_pts;
        for (i = 1; i <= _e322; ++i) {
          environ_land_real(i, m) = static_cast<double>(soil_moisture(map_soil(1, ainfo.land_index(i))));
        } }
      }
      else {
      }
      }
    } }
  }
  m_fields = env_names_landtile_real.size();
  environ_landtile_real = A3<double>(1, n_land_pts, 1, n_land_tile, 1, m_fields);
  if (l_land_any) {
    { const int _e323 = m_fields;
    for (m = 1; m <= _e323; ++m) {
      { const auto _c324 = env_names_landtile_real(m);
      if (fstreq(std::string(_c324), std::string(fldname_frac_surft))) {
        { const int _e325 = n_land_tile;
        for (j = 1; j <= _e325; ++j) {
          { const int _e326 = n_land_pts;
          for (i = 1; i <= _e326; ++i) {
            environ_landtile_real(i, j, m) = ainfo.frac_surft(i, j);
          } }
        } }
      }
      else if (fstreq(std::string(_c324), std::string(fldname_tstar_surft))) {
        { const int _e327 = n_land_pts;
        for (i = 1; i <= _e327; ++i) {
          { const int _e328 = n_land_tile;
          for (j = 1; j <= _e328; ++j) {
            environ_landtile_real(i, j, m) = static_cast<double>(tile_temperature(((map_tile(1, ainfo.land_index(i)) + j) - 1)));
          } }
        } }
      }
      else if (fstreq(std::string(_c324), std::string(fldname_z0_surft))) {
        { const int _e329 = n_land_tile;
        for (j = 1; j <= _e329; ++j) {
          { const int _e330 = n_land_pts;
          for (i = 1; i <= _e330; ++i) {
            environ_landtile_real(i, j, m) = z0_surft(i, j);
          } }
        } }
      }
      else {
      }
      }
    } }
  }
  m_fields = env_names_landtile_logical.size();
  environ_landtile_logical = A3<lg>(1, n_land_pts, 1, n_land_tile, 1, m_fields);
  if (l_land_any) {
    { const int _e331 = m_fields;
    for (m = 1; m <= _e331; ++m) {
      { const auto _c332 = env_names_landtile_logical(m);
      if (fstreq(std::string(_c332), std::string(fldname_l_active_surft))) {
        { const int _e333 = n_land_tile;
        for (j = 1; j <= _e333; ++j) {
          { const int _e334 = n_land_pts;
          for (i = 1; i <= _e334; ++i) {
            l_tile_active(i, j) = false;
          } }
        } }
        { const int _e335 = n_land_tile;
        for (j = 1; j <= _e335; ++j) {
          { const int _e336 = ainfo.surft_pts(j);
          for (i = 1; i <= _e336; ++i) {
            k = ainfo.surft_index(i, j);
            l_tile_active(k, j) = true;
          } }
        } }
        { const int _e337 = n_land_tile;
        for (j = 1; j <= _e337; ++j) {
          { const int _e338 = n_land_pts;
          for (i = 1; i <= _e338; ++i) {
            environ_landtile_logical(i, j, m) = l_tile_active(i, j);
          } }
        } }
      }
      else {
      }
      }
    } }
  }
  ancil_info_nullify(ainfo);
  ancil_info_dealloc(ainfo_data);
  m_fields = env_names_landpft_real.size();
  environ_landpft_real = A3<double>(1, n_land_pts, 1, npft, 1, m_fields);
  if (l_land_any) {
    { const int _e339 = m_fields;
    for (m = 1; m <= _e339; ++m) {
      { const auto _c340 = env_names_landpft_real(m);
      if (fstreq(std::string(_c340), std::string(fldname_lai_pft))) {
        { const int _e341 = npft;
        for (j = 1; j <= _e341; ++j) {
          { const int _e342 = n_land_pts;
          for (i = 1; i <= _e342; ++i) {
            environ_landpft_real(i, j, m) = lai_pft(i, j);
          } }
        } }
      }
      else if (fstreq(std::string(_c340), std::string(fldname_canht_pft))) {
        { const int _e343 = npft;
        for (j = 1; j <= _e343; ++j) {
          { const int _e344 = n_land_pts;
          for (i = 1; i <= _e344; ++i) {
            environ_landpft_real(i, j, m) = canht_pft(i, j);
          } }
        } }
      }
      else {
      }
      }
    } }
  }
  m_fields = emiss_names_flat.size();
  emissions_flat = A3<double>(1, seg_len, 1, 1, 1, m_fields);
  { const int _e345 = emiss_names_flat.size();
  for (m = 1; m <= _e345; ++m) {
    { const auto _c346 = emiss_names_flat(m);
    if (fstreq(std::string(_c346), std::string("emissions_C2H6"))) {
      { const int _e500f = seg_len;
      for (i = 1; i <= _e500f; ++i) {
        emissions_flat(i, 1, m) = static_cast<double>(emiss_c2h6(map_2d(1, i)));
      } }
    }
    else if (fstreq(std::string(_c346), std::string("emissions_C3H8"))) {
      { const int _e501f = seg_len;
      for (i = 1; i <= _e501f; ++i) {
        emissions_flat(i, 1, m) = static_cast<double>(emiss_c3h8(map_2d(1, i)));
      } }
    }
    else if (fstreq(std::string(_c346), std::string("emissions_C5H8"))) {
      { const int _e502f = seg_len;
      for (i = 1; i <= _e502f; ++i) {
        emissions_flat(i, 1, m) = static_cast<double>(emiss_c5h8(map_2d(1, i)));
      } }
    }
    else if (fstreq(std::string(_c346), std::string("emissions_CH4"))) {
      { const int _e503f = seg_len;
      for (i = 1; i <= _e503f; ++i) {
        emissions_flat(i, 1, m) = static_cast<double>(emiss_ch4(map_2d(1, i)));
      } }
    }
    else if (fstreq(std::string(_c346), std::string("emissions_CO"))) {
      { const int _e504f = seg_len;
      for (i = 1; i <= _e504f; ++i) {
        emissions_flat(i, 1, m) = static_cast<double>(emiss_co(map_2d(1, i)));
      } }
    }
    else if (fstreq(std::string(_c346), std::string("emissions_HCHO"))) {
      { const int _e505f = seg_len;
      for (i = 1; i <= _e505f; ++i) {
        emissions_flat(i, 1, m) = static_cast<double>(emiss_hcho(map_2d(1, i)));
      } }
    }
    else if (fstreq(std::string(_c346), std::string("emissions_Me2CO"))) {
      { const int _e506f = seg_len;
      for (i = 1; i <= _e506f; ++i) {
        emissions_flat(i, 1, m) = static_cast<double>(emiss_me2co(map_2d(1, i)));
      } }
    }
    else if (fstreq(std::string(_c346), std::string("emissions_MeCHO"))) {
      { const int _e507f = seg_len;
      for (i = 1; i <= _e507f; ++i) {
        emissions_flat(i, 1, m) = static_cast<double>(emiss_mecho(map_2d(1, i)));
      } }
    }
    else if (fstreq(std::string(_c346), std::string("emissions_MeOH"))) {
      { const int _e508f = seg_len;
      for (i = 1; i <= _e508f; ++i) {
        emissions_flat(i, 1, m) = static_cast<double>(emiss_meoh(map_2d(1, i)));
      } }
    }
    else if (fstreq(std::string(_c346), std::string("emissions_NH3"))) {
      { const int _e509f = seg_len;
      for (i = 1; i <= _e509f; ++i) {
        emissions_flat(i, 1, m) = static_cast<double>(emiss_nh3(map_2d(1, i)));
      } }
    }
    else if (fstreq(std::string(_c346), std::string("emissions_NO"))) {
      { const int _e510f = seg_len;
      for (i = 1; i <= _e510f; ++i) {
        emissions_flat(i, 1, m) = static_cast<double>(emiss_no(map_2d(1, i)));
      } }
    }
    else if (fstreq(std::string(_c346), std::string("emissions_BC_biofuel"))) {
      { const int _e347 = seg_len;
      for (i = 1; i <= _e347; ++i) {
        emissions_flat(i, 1, m) = static_cast<double>(emiss_bc_biofuel(map_2d(1, i)));
      } }
    }
    else if (fstreq(std::string(_c346), std::string("emissions_BC_fossil"))) {
      { const int _e348 = seg_len;
      for (i = 1; i <= _e348; ++i) {
        emissions_flat(i, 1, m) = static_cast<double>(emiss_bc_fossil(map_2d(1, i)));
      } }
    }
    else if (fstreq(std::string(_c346), std::string("emissions_BC_biomass_high"))) {
      { const int _e349 = seg_len;
      for (i = 1; i <= _e349; ++i) {
        emissions_flat(i, 1, m) = static_cast<double>(emiss_bc_biomass_high(map_2d(1, i)));
      } }
    }
    else if (fstreq(std::string(_c346), std::string("emissions_BC_biomass_low"))) {
      { const int _e350 = seg_len;
      for (i = 1; i <= _e350; ++i) {
        emissions_flat(i, 1, m) = static_cast<double>(emiss_bc_biomass_low(map_2d(1, i)));
      } }
    }
    else if (fstreq(std::string(_c346), std::string("emissions_DMS"))) {
      { const int _e351 = seg_len;
      for (i = 1; i <= _e351; ++i) {
        emissions_flat(i, 1, m) = static_cast<double>(emiss_dms_land(map_2d(1, i)));
      } }
    }
    else if (fstreq(std::string(_c346), std::string("emissions_Monoterp"))) {
      { const int _e352 = seg_len;
      for (i = 1; i <= _e352; ++i) {
        emissions_flat(i, 1, m) = static_cast<double>(emiss_monoterp(map_2d(1, i)));
      } }
    }
    else if (fstreq(std::string(_c346), std::string("emissions_OM_biofuel"))) {
      { const int _e353 = seg_len;
      for (i = 1; i <= _e353; ++i) {
        emissions_flat(i, 1, m) = static_cast<double>(emiss_om_biofuel(map_2d(1, i)));
      } }
    }
    else if (fstreq(std::string(_c346), std::string("emissions_OM_biomass_high"))) {
      { const int _e354 = seg_len;
      for (i = 1; i <= _e354; ++i) {
        emissions_flat(i, 1, m) = static_cast<double>(emiss_om_biomass_high(map_2d(1, i)));
      } }
    }
    else if (fstreq(std::string(_c346), std::string("emissions_OM_biomass_low"))) {
      { const int _e355 = seg_len;
      for (i = 1; i <= _e355; ++i) {
        emissions_flat(i, 1, m) = static_cast<double>(emiss_om_biomass_low(map_2d(1, i)));
      } }
    }
    else if (fstreq(std::string(_c346), std::string("emissions_OM_fossil"))) {
      { const int _e356 = seg_len;
      for (i = 1; i <= _e356; ++i) {
        emissions_flat(i, 1, m) = static_cast<double>(emiss_om_fossil(map_2d(1, i)));
      } }
    }
    else if (fstreq(std::string(_c346), std::string("emissions_SO2_high"))) {
      { const int _e357 = seg_len;
      for (i = 1; i <= _e357; ++i) {
        emissions_flat(i, 1, m) = static_cast<double>(emiss_so2_high(map_2d(1, i)));
      } }
    }
    else if (fstreq(std::string(_c346), std::string("emissions_SO2_low"))) {
      { const int _e358 = seg_len;
      for (i = 1; i <= _e358; ++i) {
        emissions_flat(i, 1, m) = static_cast<double>(emiss_so2_low(map_2d(1, i)));
      } }
    }
    else {
    }
    }
  } }
  m_fields = emiss_names_fullht.size();
  emissions_fullht = A4<double>(1, seg_len, 1, 1, 1, nlayers, 1, m_fields);
  { const int _e359 = emiss_names_fullht.size();
  for (m = 1; m <= _e359; ++m) {
    { const auto _c360 = emiss_names_fullht(m);
    if (fstreq(std::string(_c360), std::string("emissions_NO_aircrft"))) {
      { const int _e525f = seg_len;
      for (i = 1; i <= _e525f; ++i) {
        { const int _e526f = nlayers;
        for (k = 1; k <= _e526f; ++k) {
          emissions_fullht(i, 1, k, m) = static_cast<double>(emiss_no_aircrft((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c360), std::string("emissions_BC_biomass"))) {
      { const int _e_h1 = seg_len;  // hand: lines 4259-4264
      for (i = 1; i <= _e_h1; ++i) {
        { const int _e_h2 = nlayers;
        for (k = 1; k <= _e_h2; ++k) {
          emissions_fullht(i, 1, k, m) = static_cast<double>(emiss_bc_biomass((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c360), std::string("emissions_OM_biomass"))) {
      { const int _e_h1 = seg_len;  // hand: lines 4266-4271
      for (i = 1; i <= _e_h1; ++i) {
        { const int _e_h2 = nlayers;
        for (k = 1; k <= _e_h2; ++k) {
          emissions_fullht(i, 1, k, m) = static_cast<double>(emiss_om_biomass((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (fstreq(std::string(_c360), std::string("emissions_SO2_nat"))) {
      { const int _e361 = seg_len;
      for (i = 1; i <= _e361; ++i) {
        { const int _e362 = nlayers;
        for (k = 1; k <= _e362; ++k) {
          emissions_fullht(i, 1, k, m) = static_cast<double>(emiss_so2_nat((map_wth(1, i) + k)));
        } }
      } }
    }
    else {
    }
    }
  } }
  if ((chem_scheme == chem_scheme_strattrop)) {
    m_fields = env_names_fullhtphot_real.size();
    environ_fullhtphot_real = A5<double>(1, seg_len, 1, 1, 1, nlayers, 1, n_phot_spc, 1, m_fields);
    { const int _e529 = m_fields;
    for (m = 1; m <= _e529; ++m) {
      if ((fstreq(std::string(env_names_fullhtphot_real(m)), std::string(fldname_photol_rates)))) {
        { const int _e530 = n_phot_spc;
        for (jp1 = 1; jp1 <= _e530; ++jp1) {
          { const int _e531 = nlayers;
          for (k = 1; k <= _e531; ++k) {
            { const int _e532 = seg_len;
            for (i = 1; i <= _e532; ++i) {
              environ_fullhtphot_real(i, 1, k, jp1, m) = photol_rates(((map_nphot(1, i) + ((((jp1 - 1)) * ((nlayers + 1))))) + k));
            } }
          } }
        } }
      } else {
        throw std::runtime_error("aerosol_ukca_code: lines 4304-4307 not ported (not run in the BOMEX reference)");
      }
    } }
  } else {
    environ_fullhtphot_real = A5<double>(1, 1, 1, 1, 1, 1, 1, 1, 1, 0);
  }
  diag_fullht_real = A4<double>(1, seg_len, 1, 1, 1, nlayers, 1, n_req_ukca_diags_3d);
  for (int _i363 = 1; _i363 <= n_req_ukca_diags_3d; ++_i363)
    idiag_status_3d(_i363) = ukca_diag_status_inactive;
  z0h_bare_surft = decltype(z0h_bare_surft)();
  catch_surft = decltype(catch_surft)();
  catch_snow_surft = decltype(catch_snow_surft)();
  z0m_soil_gb = decltype(z0m_soil_gb)();
  l_tile_active = decltype(l_tile_active)();
  canht_pft = decltype(canht_pft)();
  lai_pft = decltype(lai_pft)();
  z0_surft = decltype(z0_surft)();
  if (svp.allocated()) svp = decltype(svp)();
  if (rel_humid_clear_sky.allocated()) rel_humid_clear_sky = decltype(rel_humid_clear_sky)();
  if (rel_humid.allocated()) rel_humid = decltype(rel_humid)();
  p_theta_lev = decltype(p_theta_lev)();
  current_time(1) = static_cast<int>(current_time_year);
  current_time(2) = static_cast<int>(current_time_month);
  current_time(3) = static_cast<int>(current_time_day);
  current_time(4) = static_cast<int>(current_time_hour);
  current_time(5) = static_cast<int>(current_time_minute);
  current_time(6) = static_cast<int>(current_time_second);
  current_time(7) = static_cast<int>(current_time_daynum);
  previous_time(1) = static_cast<int>(previous_time_year);
  previous_time(2) = static_cast<int>(previous_time_month);
  previous_time(3) = static_cast<int>(previous_time_day);
  previous_time(4) = static_cast<int>(previous_time_hour);
  previous_time(5) = static_cast<int>(previous_time_minute);
  previous_time(6) = static_cast<int>(previous_time_second);
  previous_time(7) = static_cast<int>(previous_time_daynum);
  ukca_step_control_3d_domain(static_cast<int>(timestep_number), ptr(current_time), tracer, ntp, r_theta_levels.view(), r_rho_levels.view(), error_code, ptr(previous_time), &environ_scalar_real, &environ_land_real, &environ_flat_integer, &environ_landtile_real, &environ_landpft_real, &environ_flat_real, &emissions_flat, &environ_landtile_logical, &environ_flat_logical, &environ_flatpft_real, &environ_fullht_real, &environ_fullht0_real, &environ_fullhtp1_real, &environ_bllev_real, &environ_entlev_real, &emissions_fullht, &environ_fullhtphot_real, nullptr, cm_tmp(idiag_status_3d.view()), nullptr, cm_tmp(diag_fullht_real.view()), &ukca_errmsg, &ukca_errproc);
  if ((error_code > 0)) {
    throw std::runtime_error("aerosol_ukca_code: lines 4396-4398 not ported (not run in the BOMEX reference)");
  }
  emissions_fullht = decltype(emissions_fullht)();
  emissions_flat = decltype(emissions_flat)();
  environ_fullhtphot_real = decltype(environ_fullhtphot_real)();
  environ_landpft_real = decltype(environ_landpft_real)();
  environ_landtile_logical = decltype(environ_landtile_logical)();
  environ_landtile_real = decltype(environ_landtile_real)();
  environ_land_real = decltype(environ_land_real)();
  environ_entlev_real = decltype(environ_entlev_real)();
  environ_bllev_real = decltype(environ_bllev_real)();
  environ_fullhtp1_real = decltype(environ_fullhtp1_real)();
  environ_fullht0_real = decltype(environ_fullht0_real)();
  environ_fullht_real = decltype(environ_fullht_real)();
  environ_flatpft_real = decltype(environ_flatpft_real)();
  environ_flat_logical = decltype(environ_flat_logical)();
  environ_flat_real = decltype(environ_flat_real)();
  environ_flat_integer = decltype(environ_flat_integer)();
  environ_scalar_real = decltype(environ_scalar_real)();
  { const int _e364 = tracer_names.size();
  for (m = 1; m <= _e364; ++m) {
    { const auto _c365 = tracer_names(m);
    if (fstreq(std::string(_c365), std::string(fldname_o3p))) {
      { const int _e536f = seg_len;
      for (i = 1; i <= _e536f; ++i) {
        { const int _e537f = nlayers;
        for (k = 1; k <= _e537f; ++k) {
          o3p((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        o3p((map_wth(1, i) + 0)) = o3p((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_o3))) {
      { const int _e538f = seg_len;
      for (i = 1; i <= _e538f; ++i) {
        { const int _e539f = nlayers;
        for (k = 1; k <= _e539f; ++k) {
          o3((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        o3((map_wth(1, i) + 0)) = o3((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_n))) {
      { const int _e540f = seg_len;
      for (i = 1; i <= _e540f; ++i) {
        { const int _e541f = nlayers;
        for (k = 1; k <= _e541f; ++k) {
          n((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        n((map_wth(1, i) + 0)) = n((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_no))) {
      { const int _e542f = seg_len;
      for (i = 1; i <= _e542f; ++i) {
        { const int _e543f = nlayers;
        for (k = 1; k <= _e543f; ++k) {
          no((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        no((map_wth(1, i) + 0)) = no((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_no3))) {
      { const int _e544f = seg_len;
      for (i = 1; i <= _e544f; ++i) {
        { const int _e545f = nlayers;
        for (k = 1; k <= _e545f; ++k) {
          no3((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        no3((map_wth(1, i) + 0)) = no3((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_lumped_n))) {
      { const int _e546f = seg_len;
      for (i = 1; i <= _e546f; ++i) {
        { const int _e547f = nlayers;
        for (k = 1; k <= _e547f; ++k) {
          lumped_n((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        lumped_n((map_wth(1, i) + 0)) = lumped_n((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_n2o5))) {
      { const int _e548f = seg_len;
      for (i = 1; i <= _e548f; ++i) {
        { const int _e549f = nlayers;
        for (k = 1; k <= _e549f; ++k) {
          n2o5((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        n2o5((map_wth(1, i) + 0)) = n2o5((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_ho2no2))) {
      { const int _e550f = seg_len;
      for (i = 1; i <= _e550f; ++i) {
        { const int _e551f = nlayers;
        for (k = 1; k <= _e551f; ++k) {
          ho2no2((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        ho2no2((map_wth(1, i) + 0)) = ho2no2((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_hono2))) {
      { const int _e552f = seg_len;
      for (i = 1; i <= _e552f; ++i) {
        { const int _e553f = nlayers;
        for (k = 1; k <= _e553f; ++k) {
          hono2((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        hono2((map_wth(1, i) + 0)) = hono2((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_h2o2))) {
      { const int _e366 = seg_len;
      for (i = 1; i <= _e366; ++i) {
        { const int _e367 = nlayers;
        for (k = 1; k <= _e367; ++k) {
          h2o2((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        h2o2((map_wth(1, i) + 0)) = h2o2((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_ch4))) {
      { const int _e556f = seg_len;
      for (i = 1; i <= _e556f; ++i) {
        { const int _e557f = nlayers;
        for (k = 1; k <= _e557f; ++k) {
          ch4((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        ch4((map_wth(1, i) + 0)) = ch4((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_co))) {
      { const int _e558f = seg_len;
      for (i = 1; i <= _e558f; ++i) {
        { const int _e559f = nlayers;
        for (k = 1; k <= _e559f; ++k) {
          co((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        co((map_wth(1, i) + 0)) = co((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_hcho))) {
      { const int _e560f = seg_len;
      for (i = 1; i <= _e560f; ++i) {
        { const int _e561f = nlayers;
        for (k = 1; k <= _e561f; ++k) {
          hcho((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        hcho((map_wth(1, i) + 0)) = hcho((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_meoo))) {
      { const int _e562f = seg_len;
      for (i = 1; i <= _e562f; ++i) {
        { const int _e563f = nlayers;
        for (k = 1; k <= _e563f; ++k) {
          meoo((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        meoo((map_wth(1, i) + 0)) = meoo((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_meooh))) {
      { const int _e564f = seg_len;
      for (i = 1; i <= _e564f; ++i) {
        { const int _e565f = nlayers;
        for (k = 1; k <= _e565f; ++k) {
          meooh((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        meooh((map_wth(1, i) + 0)) = meooh((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_h))) {
      { const int _e566f = seg_len;
      for (i = 1; i <= _e566f; ++i) {
        { const int _e567f = nlayers;
        for (k = 1; k <= _e567f; ++k) {
          h((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        h((map_wth(1, i) + 0)) = h((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_ch2o))) {
    }
    else if (fstreq(std::string(_c365), std::string(fldname_oh))) {
      { const int _e568f = seg_len;
      for (i = 1; i <= _e568f; ++i) {
        { const int _e569f = nlayers;
        for (k = 1; k <= _e569f; ++k) {
          oh((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        oh((map_wth(1, i) + 0)) = oh((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_ho2))) {
      { const int _e570f = seg_len;
      for (i = 1; i <= _e570f; ++i) {
        { const int _e571f = nlayers;
        for (k = 1; k <= _e571f; ++k) {
          ho2((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        ho2((map_wth(1, i) + 0)) = ho2((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_cl))) {
      { const int _e572f = seg_len;
      for (i = 1; i <= _e572f; ++i) {
        { const int _e573f = nlayers;
        for (k = 1; k <= _e573f; ++k) {
          cl((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        cl((map_wth(1, i) + 0)) = cl((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_cl2o2))) {
      { const int _e574f = seg_len;
      for (i = 1; i <= _e574f; ++i) {
        { const int _e575f = nlayers;
        for (k = 1; k <= _e575f; ++k) {
          cl2o2((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        cl2o2((map_wth(1, i) + 0)) = cl2o2((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_clo))) {
      { const int _e576f = seg_len;
      for (i = 1; i <= _e576f; ++i) {
        { const int _e577f = nlayers;
        for (k = 1; k <= _e577f; ++k) {
          clo((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        clo((map_wth(1, i) + 0)) = clo((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_oclo))) {
      { const int _e578f = seg_len;
      for (i = 1; i <= _e578f; ++i) {
        { const int _e579f = nlayers;
        for (k = 1; k <= _e579f; ++k) {
          oclo((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        oclo((map_wth(1, i) + 0)) = oclo((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_br))) {
      { const int _e580f = seg_len;
      for (i = 1; i <= _e580f; ++i) {
        { const int _e581f = nlayers;
        for (k = 1; k <= _e581f; ++k) {
          br((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        br((map_wth(1, i) + 0)) = br((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_lumped_br))) {
      { const int _e582f = seg_len;
      for (i = 1; i <= _e582f; ++i) {
        { const int _e583f = nlayers;
        for (k = 1; k <= _e583f; ++k) {
          lumped_br((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        lumped_br((map_wth(1, i) + 0)) = lumped_br((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_brcl))) {
      { const int _e584f = seg_len;
      for (i = 1; i <= _e584f; ++i) {
        { const int _e585f = nlayers;
        for (k = 1; k <= _e585f; ++k) {
          brcl((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        brcl((map_wth(1, i) + 0)) = brcl((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_brono2))) {
      { const int _e586f = seg_len;
      for (i = 1; i <= _e586f; ++i) {
        { const int _e587f = nlayers;
        for (k = 1; k <= _e587f; ++k) {
          brono2((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        brono2((map_wth(1, i) + 0)) = brono2((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_n2o))) {
      { const int _e588f = seg_len;
      for (i = 1; i <= _e588f; ++i) {
        { const int _e589f = nlayers;
        for (k = 1; k <= _e589f; ++k) {
          n2o((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        n2o((map_wth(1, i) + 0)) = n2o((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_lumped_cl))) {
      { const int _e590f = seg_len;
      for (i = 1; i <= _e590f; ++i) {
        { const int _e591f = nlayers;
        for (k = 1; k <= _e591f; ++k) {
          lumped_cl((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        lumped_cl((map_wth(1, i) + 0)) = lumped_cl((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_hocl))) {
      { const int _e592f = seg_len;
      for (i = 1; i <= _e592f; ++i) {
        { const int _e593f = nlayers;
        for (k = 1; k <= _e593f; ++k) {
          hocl((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        hocl((map_wth(1, i) + 0)) = hocl((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_hbr))) {
      { const int _e594f = seg_len;
      for (i = 1; i <= _e594f; ++i) {
        { const int _e595f = nlayers;
        for (k = 1; k <= _e595f; ++k) {
          hbr((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        hbr((map_wth(1, i) + 0)) = hbr((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_hobr))) {
      { const int _e596f = seg_len;
      for (i = 1; i <= _e596f; ++i) {
        { const int _e597f = nlayers;
        for (k = 1; k <= _e597f; ++k) {
          hobr((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        hobr((map_wth(1, i) + 0)) = hobr((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_clono2))) {
      { const int _e598f = seg_len;
      for (i = 1; i <= _e598f; ++i) {
        { const int _e599f = nlayers;
        for (k = 1; k <= _e599f; ++k) {
          clono2((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        clono2((map_wth(1, i) + 0)) = clono2((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_cfcl3))) {
      { const int _e600f = seg_len;
      for (i = 1; i <= _e600f; ++i) {
        { const int _e601f = nlayers;
        for (k = 1; k <= _e601f; ++k) {
          cfcl3((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        cfcl3((map_wth(1, i) + 0)) = cfcl3((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_cf2cl2))) {
      { const int _e602f = seg_len;
      for (i = 1; i <= _e602f; ++i) {
        { const int _e603f = nlayers;
        for (k = 1; k <= _e603f; ++k) {
          cf2cl2((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        cf2cl2((map_wth(1, i) + 0)) = cf2cl2((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_mebr))) {
      { const int _e604f = seg_len;
      for (i = 1; i <= _e604f; ++i) {
        { const int _e605f = nlayers;
        for (k = 1; k <= _e605f; ++k) {
          mebr((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        mebr((map_wth(1, i) + 0)) = mebr((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_hono))) {
      { const int _e606f = seg_len;
      for (i = 1; i <= _e606f; ++i) {
        { const int _e607f = nlayers;
        for (k = 1; k <= _e607f; ++k) {
          hono((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        hono((map_wth(1, i) + 0)) = hono((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_c2h6))) {
      { const int _e608f = seg_len;
      for (i = 1; i <= _e608f; ++i) {
        { const int _e609f = nlayers;
        for (k = 1; k <= _e609f; ++k) {
          c2h6((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        c2h6((map_wth(1, i) + 0)) = c2h6((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_etoo))) {
      { const int _e610f = seg_len;
      for (i = 1; i <= _e610f; ++i) {
        { const int _e611f = nlayers;
        for (k = 1; k <= _e611f; ++k) {
          etoo((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        etoo((map_wth(1, i) + 0)) = etoo((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_etooh))) {
      { const int _e612f = seg_len;
      for (i = 1; i <= _e612f; ++i) {
        { const int _e613f = nlayers;
        for (k = 1; k <= _e613f; ++k) {
          etooh((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        etooh((map_wth(1, i) + 0)) = etooh((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_mecho))) {
      { const int _e614f = seg_len;
      for (i = 1; i <= _e614f; ++i) {
        { const int _e615f = nlayers;
        for (k = 1; k <= _e615f; ++k) {
          mecho((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        mecho((map_wth(1, i) + 0)) = mecho((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_meco3))) {
      { const int _e616f = seg_len;
      for (i = 1; i <= _e616f; ++i) {
        { const int _e617f = nlayers;
        for (k = 1; k <= _e617f; ++k) {
          meco3((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        meco3((map_wth(1, i) + 0)) = meco3((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_pan))) {
      { const int _e618f = seg_len;
      for (i = 1; i <= _e618f; ++i) {
        { const int _e619f = nlayers;
        for (k = 1; k <= _e619f; ++k) {
          pan((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        pan((map_wth(1, i) + 0)) = pan((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_c3h8))) {
      { const int _e620f = seg_len;
      for (i = 1; i <= _e620f; ++i) {
        { const int _e621f = nlayers;
        for (k = 1; k <= _e621f; ++k) {
          c3h8((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        c3h8((map_wth(1, i) + 0)) = c3h8((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_n_proo))) {
      { const int _e622f = seg_len;
      for (i = 1; i <= _e622f; ++i) {
        { const int _e623f = nlayers;
        for (k = 1; k <= _e623f; ++k) {
          n_proo((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        n_proo((map_wth(1, i) + 0)) = n_proo((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_i_proo))) {
      { const int _e624f = seg_len;
      for (i = 1; i <= _e624f; ++i) {
        { const int _e625f = nlayers;
        for (k = 1; k <= _e625f; ++k) {
          i_proo((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        i_proo((map_wth(1, i) + 0)) = i_proo((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_n_prooh))) {
      { const int _e626f = seg_len;
      for (i = 1; i <= _e626f; ++i) {
        { const int _e627f = nlayers;
        for (k = 1; k <= _e627f; ++k) {
          n_prooh((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        n_prooh((map_wth(1, i) + 0)) = n_prooh((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_i_prooh))) {
      { const int _e628f = seg_len;
      for (i = 1; i <= _e628f; ++i) {
        { const int _e629f = nlayers;
        for (k = 1; k <= _e629f; ++k) {
          i_prooh((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        i_prooh((map_wth(1, i) + 0)) = i_prooh((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_etcho))) {
      { const int _e630f = seg_len;
      for (i = 1; i <= _e630f; ++i) {
        { const int _e631f = nlayers;
        for (k = 1; k <= _e631f; ++k) {
          etcho((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        etcho((map_wth(1, i) + 0)) = etcho((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_etco3))) {
      { const int _e632f = seg_len;
      for (i = 1; i <= _e632f; ++i) {
        { const int _e633f = nlayers;
        for (k = 1; k <= _e633f; ++k) {
          etco3((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        etco3((map_wth(1, i) + 0)) = etco3((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_me2co))) {
      { const int _e634f = seg_len;
      for (i = 1; i <= _e634f; ++i) {
        { const int _e635f = nlayers;
        for (k = 1; k <= _e635f; ++k) {
          me2co((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        me2co((map_wth(1, i) + 0)) = me2co((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_mecoch2oo))) {
      { const int _e636f = seg_len;
      for (i = 1; i <= _e636f; ++i) {
        { const int _e637f = nlayers;
        for (k = 1; k <= _e637f; ++k) {
          mecoch2oo((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        mecoch2oo((map_wth(1, i) + 0)) = mecoch2oo((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_mecoch2ooh))) {
      { const int _e638f = seg_len;
      for (i = 1; i <= _e638f; ++i) {
        { const int _e639f = nlayers;
        for (k = 1; k <= _e639f; ++k) {
          mecoch2ooh((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        mecoch2ooh((map_wth(1, i) + 0)) = mecoch2ooh((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_ppan))) {
      { const int _e640f = seg_len;
      for (i = 1; i <= _e640f; ++i) {
        { const int _e641f = nlayers;
        for (k = 1; k <= _e641f; ++k) {
          ppan((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        ppan((map_wth(1, i) + 0)) = ppan((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_meono2))) {
      { const int _e642f = seg_len;
      for (i = 1; i <= _e642f; ++i) {
        { const int _e643f = nlayers;
        for (k = 1; k <= _e643f; ++k) {
          meono2((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        meono2((map_wth(1, i) + 0)) = meono2((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_c5h8))) {
      { const int _e644f = seg_len;
      for (i = 1; i <= _e644f; ++i) {
        { const int _e645f = nlayers;
        for (k = 1; k <= _e645f; ++k) {
          c5h8((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        c5h8((map_wth(1, i) + 0)) = c5h8((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_iso2))) {
      { const int _e646f = seg_len;
      for (i = 1; i <= _e646f; ++i) {
        { const int _e647f = nlayers;
        for (k = 1; k <= _e647f; ++k) {
          iso2((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        iso2((map_wth(1, i) + 0)) = iso2((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_isooh))) {
      { const int _e648f = seg_len;
      for (i = 1; i <= _e648f; ++i) {
        { const int _e649f = nlayers;
        for (k = 1; k <= _e649f; ++k) {
          isooh((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        isooh((map_wth(1, i) + 0)) = isooh((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_ison))) {
      { const int _e650f = seg_len;
      for (i = 1; i <= _e650f; ++i) {
        { const int _e651f = nlayers;
        for (k = 1; k <= _e651f; ++k) {
          ison((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        ison((map_wth(1, i) + 0)) = ison((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_macr))) {
      { const int _e652f = seg_len;
      for (i = 1; i <= _e652f; ++i) {
        { const int _e653f = nlayers;
        for (k = 1; k <= _e653f; ++k) {
          macr((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        macr((map_wth(1, i) + 0)) = macr((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_macrooh))) {
      { const int _e654f = seg_len;
      for (i = 1; i <= _e654f; ++i) {
        { const int _e655f = nlayers;
        for (k = 1; k <= _e655f; ++k) {
          macrooh((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        macrooh((map_wth(1, i) + 0)) = macrooh((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_macro2))) {
      { const int _e656f = seg_len;
      for (i = 1; i <= _e656f; ++i) {
        { const int _e657f = nlayers;
        for (k = 1; k <= _e657f; ++k) {
          macro2((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        macro2((map_wth(1, i) + 0)) = macro2((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_mpan))) {
      { const int _e658f = seg_len;
      for (i = 1; i <= _e658f; ++i) {
        { const int _e659f = nlayers;
        for (k = 1; k <= _e659f; ++k) {
          mpan((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        mpan((map_wth(1, i) + 0)) = mpan((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_hacet))) {
      { const int _e660f = seg_len;
      for (i = 1; i <= _e660f; ++i) {
        { const int _e661f = nlayers;
        for (k = 1; k <= _e661f; ++k) {
          hacet((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        hacet((map_wth(1, i) + 0)) = hacet((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_mgly))) {
      { const int _e662f = seg_len;
      for (i = 1; i <= _e662f; ++i) {
        { const int _e663f = nlayers;
        for (k = 1; k <= _e663f; ++k) {
          mgly((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        mgly((map_wth(1, i) + 0)) = mgly((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_nald))) {
      { const int _e664f = seg_len;
      for (i = 1; i <= _e664f; ++i) {
        { const int _e665f = nlayers;
        for (k = 1; k <= _e665f; ++k) {
          nald((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        nald((map_wth(1, i) + 0)) = nald((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_hcooh))) {
      { const int _e666f = seg_len;
      for (i = 1; i <= _e666f; ++i) {
        { const int _e667f = nlayers;
        for (k = 1; k <= _e667f; ++k) {
          hcooh((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        hcooh((map_wth(1, i) + 0)) = hcooh((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_meco3h))) {
      { const int _e668f = seg_len;
      for (i = 1; i <= _e668f; ++i) {
        { const int _e669f = nlayers;
        for (k = 1; k <= _e669f; ++k) {
          meco3h((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        meco3h((map_wth(1, i) + 0)) = meco3h((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_meco2h))) {
      { const int _e670f = seg_len;
      for (i = 1; i <= _e670f; ++i) {
        { const int _e671f = nlayers;
        for (k = 1; k <= _e671f; ++k) {
          meco2h((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        meco2h((map_wth(1, i) + 0)) = meco2h((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_h2))) {
      { const int _e672f = seg_len;
      for (i = 1; i <= _e672f; ++i) {
        { const int _e673f = nlayers;
        for (k = 1; k <= _e673f; ++k) {
          h2((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        h2((map_wth(1, i) + 0)) = h2((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_meoh))) {
      { const int _e674f = seg_len;
      for (i = 1; i <= _e674f; ++i) {
        { const int _e675f = nlayers;
        for (k = 1; k <= _e675f; ++k) {
          meoh((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        meoh((map_wth(1, i) + 0)) = meoh((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_msa))) {
      { const int _e676f = seg_len;
      for (i = 1; i <= _e676f; ++i) {
        { const int _e677f = nlayers;
        for (k = 1; k <= _e677f; ++k) {
          msa((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        msa((map_wth(1, i) + 0)) = msa((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_nh3))) {
      { const int _e678f = seg_len;
      for (i = 1; i <= _e678f; ++i) {
        { const int _e679f = nlayers;
        for (k = 1; k <= _e679f; ++k) {
          nh3((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        nh3((map_wth(1, i) + 0)) = nh3((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_cs2))) {
      { const int _e680f = seg_len;
      for (i = 1; i <= _e680f; ++i) {
        { const int _e681f = nlayers;
        for (k = 1; k <= _e681f; ++k) {
          cs2((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        cs2((map_wth(1, i) + 0)) = cs2((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_csul))) {
      { const int _e682f = seg_len;
      for (i = 1; i <= _e682f; ++i) {
        { const int _e683f = nlayers;
        for (k = 1; k <= _e683f; ++k) {
          csul((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        csul((map_wth(1, i) + 0)) = csul((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_h2s))) {
      { const int _e684f = seg_len;
      for (i = 1; i <= _e684f; ++i) {
        { const int _e685f = nlayers;
        for (k = 1; k <= _e685f; ++k) {
          h2s((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        h2s((map_wth(1, i) + 0)) = h2s((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_so3))) {
      { const int _e686f = seg_len;
      for (i = 1; i <= _e686f; ++i) {
        { const int _e687f = nlayers;
        for (k = 1; k <= _e687f; ++k) {
          so3((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        so3((map_wth(1, i) + 0)) = so3((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_passive_o3))) {
      { const int _e688f = seg_len;
      for (i = 1; i <= _e688f; ++i) {
        { const int _e689f = nlayers;
        for (k = 1; k <= _e689f; ++k) {
          passive_o3((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        passive_o3((map_wth(1, i) + 0)) = passive_o3((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_age_of_air))) {
      throw std::runtime_error("aerosol_ukca_code: lines 5126-5133 not ported (not run in the BOMEX reference)");
    }
    else if (fstreq(std::string(_c365), std::string(fldname_dms))) {
      { const int _e368 = seg_len;
      for (i = 1; i <= _e368; ++i) {
        { const int _e369 = nlayers;
        for (k = 1; k <= _e369; ++k) {
          dms((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        dms((map_wth(1, i) + 0)) = dms((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_so2))) {
      { const int _e370 = seg_len;
      for (i = 1; i <= _e370; ++i) {
        { const int _e371 = nlayers;
        for (k = 1; k <= _e371; ++k) {
          so2((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        so2((map_wth(1, i) + 0)) = so2((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_h2so4))) {
      { const int _e372 = seg_len;
      for (i = 1; i <= _e372; ++i) {
        { const int _e373 = nlayers;
        for (k = 1; k <= _e373; ++k) {
          h2so4((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        h2so4((map_wth(1, i) + 0)) = h2so4((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_dmso))) {
      { const int _e374 = seg_len;
      for (i = 1; i <= _e374; ++i) {
        { const int _e375 = nlayers;
        for (k = 1; k <= _e375; ++k) {
          dmso((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        dmso((map_wth(1, i) + 0)) = dmso((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_monoterpene))) {
      { const int _e376 = seg_len;
      for (i = 1; i <= _e376; ++i) {
        { const int _e377 = nlayers;
        for (k = 1; k <= _e377; ++k) {
          monoterpene((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        monoterpene((map_wth(1, i) + 0)) = monoterpene((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_secondary_organic))) {
      { const int _e378 = seg_len;
      for (i = 1; i <= _e378; ++i) {
        { const int _e379 = nlayers;
        for (k = 1; k <= _e379; ++k) {
          secondary_organic((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        secondary_organic((map_wth(1, i) + 0)) = secondary_organic((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_n_nuc_sol))) {
      { const int _e380 = seg_len;
      for (i = 1; i <= _e380; ++i) {
        { const int _e381 = nlayers;
        for (k = 1; k <= _e381; ++k) {
          n_nuc_sol((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        n_nuc_sol((map_wth(1, i) + 0)) = n_nuc_sol((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_nuc_sol_su))) {
      { const int _e382 = seg_len;
      for (i = 1; i <= _e382; ++i) {
        { const int _e383 = nlayers;
        for (k = 1; k <= _e383; ++k) {
          nuc_sol_su((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        nuc_sol_su((map_wth(1, i) + 0)) = nuc_sol_su((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_nuc_sol_om))) {
      { const int _e384 = seg_len;
      for (i = 1; i <= _e384; ++i) {
        { const int _e385 = nlayers;
        for (k = 1; k <= _e385; ++k) {
          nuc_sol_om((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        nuc_sol_om((map_wth(1, i) + 0)) = nuc_sol_om((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_n_ait_sol))) {
      { const int _e386 = seg_len;
      for (i = 1; i <= _e386; ++i) {
        { const int _e387 = nlayers;
        for (k = 1; k <= _e387; ++k) {
          n_ait_sol((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        n_ait_sol((map_wth(1, i) + 0)) = n_ait_sol((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_ait_sol_su))) {
      { const int _e388 = seg_len;
      for (i = 1; i <= _e388; ++i) {
        { const int _e389 = nlayers;
        for (k = 1; k <= _e389; ++k) {
          ait_sol_su((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        ait_sol_su((map_wth(1, i) + 0)) = ait_sol_su((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_ait_sol_bc))) {
      { const int _e390 = seg_len;
      for (i = 1; i <= _e390; ++i) {
        { const int _e391 = nlayers;
        for (k = 1; k <= _e391; ++k) {
          ait_sol_bc((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        ait_sol_bc((map_wth(1, i) + 0)) = ait_sol_bc((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_ait_sol_om))) {
      { const int _e392 = seg_len;
      for (i = 1; i <= _e392; ++i) {
        { const int _e393 = nlayers;
        for (k = 1; k <= _e393; ++k) {
          ait_sol_om((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        ait_sol_om((map_wth(1, i) + 0)) = ait_sol_om((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_n_acc_sol))) {
      { const int _e394 = seg_len;
      for (i = 1; i <= _e394; ++i) {
        { const int _e395 = nlayers;
        for (k = 1; k <= _e395; ++k) {
          n_acc_sol((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        n_acc_sol((map_wth(1, i) + 0)) = n_acc_sol((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_acc_sol_su))) {
      { const int _e396 = seg_len;
      for (i = 1; i <= _e396; ++i) {
        { const int _e397 = nlayers;
        for (k = 1; k <= _e397; ++k) {
          acc_sol_su((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        acc_sol_su((map_wth(1, i) + 0)) = acc_sol_su((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_acc_sol_bc))) {
      { const int _e398 = seg_len;
      for (i = 1; i <= _e398; ++i) {
        { const int _e399 = nlayers;
        for (k = 1; k <= _e399; ++k) {
          acc_sol_bc((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        acc_sol_bc((map_wth(1, i) + 0)) = acc_sol_bc((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_acc_sol_om))) {
      { const int _e400 = seg_len;
      for (i = 1; i <= _e400; ++i) {
        { const int _e401 = nlayers;
        for (k = 1; k <= _e401; ++k) {
          acc_sol_om((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        acc_sol_om((map_wth(1, i) + 0)) = acc_sol_om((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_acc_sol_ss))) {
      { const int _e402 = seg_len;
      for (i = 1; i <= _e402; ++i) {
        { const int _e403 = nlayers;
        for (k = 1; k <= _e403; ++k) {
          acc_sol_ss((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        acc_sol_ss((map_wth(1, i) + 0)) = acc_sol_ss((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_acc_sol_du))) {
    }
    else if (fstreq(std::string(_c365), std::string(fldname_n_cor_sol))) {
      { const int _e404 = seg_len;
      for (i = 1; i <= _e404; ++i) {
        { const int _e405 = nlayers;
        for (k = 1; k <= _e405; ++k) {
          n_cor_sol((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        n_cor_sol((map_wth(1, i) + 0)) = n_cor_sol((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_cor_sol_su))) {
      { const int _e406 = seg_len;
      for (i = 1; i <= _e406; ++i) {
        { const int _e407 = nlayers;
        for (k = 1; k <= _e407; ++k) {
          cor_sol_su((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        cor_sol_su((map_wth(1, i) + 0)) = cor_sol_su((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_cor_sol_bc))) {
      { const int _e408 = seg_len;
      for (i = 1; i <= _e408; ++i) {
        { const int _e409 = nlayers;
        for (k = 1; k <= _e409; ++k) {
          cor_sol_bc((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        cor_sol_bc((map_wth(1, i) + 0)) = cor_sol_bc((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_cor_sol_om))) {
      { const int _e410 = seg_len;
      for (i = 1; i <= _e410; ++i) {
        { const int _e411 = nlayers;
        for (k = 1; k <= _e411; ++k) {
          cor_sol_om((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        cor_sol_om((map_wth(1, i) + 0)) = cor_sol_om((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_cor_sol_ss))) {
      { const int _e412 = seg_len;
      for (i = 1; i <= _e412; ++i) {
        { const int _e413 = nlayers;
        for (k = 1; k <= _e413; ++k) {
          cor_sol_ss((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        cor_sol_ss((map_wth(1, i) + 0)) = cor_sol_ss((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_cor_sol_du))) {
    }
    else if (fstreq(std::string(_c365), std::string(fldname_n_ait_ins))) {
      { const int _e414 = seg_len;
      for (i = 1; i <= _e414; ++i) {
        { const int _e415 = nlayers;
        for (k = 1; k <= _e415; ++k) {
          n_ait_ins((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        n_ait_ins((map_wth(1, i) + 0)) = n_ait_ins((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_ait_ins_bc))) {
      { const int _e416 = seg_len;
      for (i = 1; i <= _e416; ++i) {
        { const int _e417 = nlayers;
        for (k = 1; k <= _e417; ++k) {
          ait_ins_bc((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        ait_ins_bc((map_wth(1, i) + 0)) = ait_ins_bc((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_ait_ins_om))) {
      { const int _e418 = seg_len;
      for (i = 1; i <= _e418; ++i) {
        { const int _e419 = nlayers;
        for (k = 1; k <= _e419; ++k) {
          ait_ins_om((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        ait_ins_om((map_wth(1, i) + 0)) = ait_ins_om((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_n_acc_ins))) {
      { const int _e420 = seg_len;
      for (i = 1; i <= _e420; ++i) {
        { const int _e421 = nlayers;
        for (k = 1; k <= _e421; ++k) {
          n_acc_ins((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        n_acc_ins((map_wth(1, i) + 0)) = n_acc_ins((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_acc_ins_du))) {
      { const int _e422 = seg_len;
      for (i = 1; i <= _e422; ++i) {
        { const int _e423 = nlayers;
        for (k = 1; k <= _e423; ++k) {
          acc_ins_du((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        acc_ins_du((map_wth(1, i) + 0)) = acc_ins_du((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_n_cor_ins))) {
      { const int _e424 = seg_len;
      for (i = 1; i <= _e424; ++i) {
        { const int _e425 = nlayers;
        for (k = 1; k <= _e425; ++k) {
          n_cor_ins((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        n_cor_ins((map_wth(1, i) + 0)) = n_cor_ins((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c365), std::string(fldname_cor_ins_du))) {
      { const int _e426 = seg_len;
      for (i = 1; i <= _e426; ++i) {
        { const int _e427 = nlayers;
        for (k = 1; k <= _e427; ++k) {
          cor_ins_du((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        cor_ins_du((map_wth(1, i) + 0)) = cor_ins_du((map_wth(1, i) + 1));
      } }
    }
    }
  } }
  { const int _e428 = ntp_names.size();
  for (m = 1; m <= _e428; ++m) {
    { const auto _c429 = ntp_names(m);
    if (fstreq(std::string(_c429), std::string(fldname_cloud_drop_no_conc))) {
      { const int _e430 = seg_len;
      for (i = 1; i <= _e430; ++i) {
        { const int _e431 = nlayers;
        for (k = 1; k <= _e431; ++k) {
          cloud_drop_no_conc((map_wth(1, i) + k)) = static_cast<double>(fmax2(5.0e6, ntp(i, 1, k, m)));
        } }
        cloud_drop_no_conc((map_wth(1, i) + 0)) = cloud_drop_no_conc((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c429), std::string(fldname_surfarea))) {
    }
    else if (fstreq(std::string(_c429), std::string(fldname_drydp_ait_sol))) {
      { const int _e432 = seg_len;
      for (i = 1; i <= _e432; ++i) {
        { const int _e433 = nlayers;
        for (k = 1; k <= _e433; ++k) {
          drydp_ait_sol((map_wth(1, i) + k)) = static_cast<double>(ntp(i, 1, k, m));
        } }
        drydp_ait_sol((map_wth(1, i) + 0)) = drydp_ait_sol((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c429), std::string(fldname_drydp_acc_sol))) {
      { const int _e434 = seg_len;
      for (i = 1; i <= _e434; ++i) {
        { const int _e435 = nlayers;
        for (k = 1; k <= _e435; ++k) {
          drydp_acc_sol((map_wth(1, i) + k)) = static_cast<double>(ntp(i, 1, k, m));
        } }
        drydp_acc_sol((map_wth(1, i) + 0)) = drydp_acc_sol((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c429), std::string(fldname_drydp_cor_sol))) {
      { const int _e436 = seg_len;
      for (i = 1; i <= _e436; ++i) {
        { const int _e437 = nlayers;
        for (k = 1; k <= _e437; ++k) {
          drydp_cor_sol((map_wth(1, i) + k)) = static_cast<double>(ntp(i, 1, k, m));
        } }
        drydp_cor_sol((map_wth(1, i) + 0)) = drydp_cor_sol((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c429), std::string(fldname_drydp_ait_ins))) {
      { const int _e438 = seg_len;
      for (i = 1; i <= _e438; ++i) {
        { const int _e439 = nlayers;
        for (k = 1; k <= _e439; ++k) {
          drydp_ait_ins((map_wth(1, i) + k)) = static_cast<double>(ntp(i, 1, k, m));
        } }
        drydp_ait_ins((map_wth(1, i) + 0)) = drydp_ait_ins((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c429), std::string(fldname_drydp_acc_ins))) {
      { const int _e440 = seg_len;
      for (i = 1; i <= _e440; ++i) {
        { const int _e441 = nlayers;
        for (k = 1; k <= _e441; ++k) {
          drydp_acc_ins((map_wth(1, i) + k)) = static_cast<double>(ntp(i, 1, k, m));
        } }
        drydp_acc_ins((map_wth(1, i) + 0)) = drydp_acc_ins((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c429), std::string(fldname_drydp_cor_ins))) {
      { const int _e442 = seg_len;
      for (i = 1; i <= _e442; ++i) {
        { const int _e443 = nlayers;
        for (k = 1; k <= _e443; ++k) {
          drydp_cor_ins((map_wth(1, i) + k)) = static_cast<double>(ntp(i, 1, k, m));
        } }
        drydp_cor_ins((map_wth(1, i) + 0)) = drydp_cor_ins((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c429), std::string(fldname_wetdp_ait_sol))) {
      { const int _e444 = seg_len;
      for (i = 1; i <= _e444; ++i) {
        { const int _e445 = nlayers;
        for (k = 1; k <= _e445; ++k) {
          wetdp_ait_sol((map_wth(1, i) + k)) = static_cast<double>(ntp(i, 1, k, m));
        } }
        wetdp_ait_sol((map_wth(1, i) + 0)) = wetdp_ait_sol((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c429), std::string(fldname_wetdp_acc_sol))) {
      { const int _e446 = seg_len;
      for (i = 1; i <= _e446; ++i) {
        { const int _e447 = nlayers;
        for (k = 1; k <= _e447; ++k) {
          wetdp_acc_sol((map_wth(1, i) + k)) = static_cast<double>(ntp(i, 1, k, m));
        } }
        wetdp_acc_sol((map_wth(1, i) + 0)) = wetdp_acc_sol((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c429), std::string(fldname_wetdp_cor_sol))) {
      { const int _e448 = seg_len;
      for (i = 1; i <= _e448; ++i) {
        { const int _e449 = nlayers;
        for (k = 1; k <= _e449; ++k) {
          wetdp_cor_sol((map_wth(1, i) + k)) = static_cast<double>(ntp(i, 1, k, m));
        } }
        wetdp_cor_sol((map_wth(1, i) + 0)) = wetdp_cor_sol((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c429), std::string(fldname_rhopar_ait_sol))) {
      { const int _e450 = seg_len;
      for (i = 1; i <= _e450; ++i) {
        { const int _e451 = nlayers;
        for (k = 1; k <= _e451; ++k) {
          rhopar_ait_sol((map_wth(1, i) + k)) = static_cast<double>(ntp(i, 1, k, m));
        } }
        rhopar_ait_sol((map_wth(1, i) + 0)) = rhopar_ait_sol((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c429), std::string(fldname_rhopar_acc_sol))) {
      { const int _e452 = seg_len;
      for (i = 1; i <= _e452; ++i) {
        { const int _e453 = nlayers;
        for (k = 1; k <= _e453; ++k) {
          rhopar_acc_sol((map_wth(1, i) + k)) = static_cast<double>(ntp(i, 1, k, m));
        } }
        rhopar_acc_sol((map_wth(1, i) + 0)) = rhopar_acc_sol((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c429), std::string(fldname_rhopar_cor_sol))) {
      { const int _e454 = seg_len;
      for (i = 1; i <= _e454; ++i) {
        { const int _e455 = nlayers;
        for (k = 1; k <= _e455; ++k) {
          rhopar_cor_sol((map_wth(1, i) + k)) = static_cast<double>(ntp(i, 1, k, m));
        } }
        rhopar_cor_sol((map_wth(1, i) + 0)) = rhopar_cor_sol((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c429), std::string(fldname_rhopar_ait_ins))) {
      { const int _e456 = seg_len;
      for (i = 1; i <= _e456; ++i) {
        { const int _e457 = nlayers;
        for (k = 1; k <= _e457; ++k) {
          rhopar_ait_ins((map_wth(1, i) + k)) = static_cast<double>(ntp(i, 1, k, m));
        } }
        rhopar_ait_ins((map_wth(1, i) + 0)) = rhopar_ait_ins((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c429), std::string(fldname_rhopar_acc_ins))) {
      { const int _e458 = seg_len;
      for (i = 1; i <= _e458; ++i) {
        { const int _e459 = nlayers;
        for (k = 1; k <= _e459; ++k) {
          rhopar_acc_ins((map_wth(1, i) + k)) = static_cast<double>(ntp(i, 1, k, m));
        } }
        rhopar_acc_ins((map_wth(1, i) + 0)) = rhopar_acc_ins((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c429), std::string(fldname_rhopar_cor_ins))) {
      { const int _e460 = seg_len;
      for (i = 1; i <= _e460; ++i) {
        { const int _e461 = nlayers;
        for (k = 1; k <= _e461; ++k) {
          rhopar_cor_ins((map_wth(1, i) + k)) = static_cast<double>(ntp(i, 1, k, m));
        } }
        rhopar_cor_ins((map_wth(1, i) + 0)) = rhopar_cor_ins((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c429), std::string(fldname_pvol_su_ait_sol))) {
      { const int _e462 = seg_len;
      for (i = 1; i <= _e462; ++i) {
        { const int _e463 = nlayers;
        for (k = 1; k <= _e463; ++k) {
          pvol_su_ait_sol((map_wth(1, i) + k)) = static_cast<double>(ntp(i, 1, k, m));
        } }
        pvol_su_ait_sol((map_wth(1, i) + 0)) = pvol_su_ait_sol((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c429), std::string(fldname_pvol_bc_ait_sol))) {
      { const int _e464 = seg_len;
      for (i = 1; i <= _e464; ++i) {
        { const int _e465 = nlayers;
        for (k = 1; k <= _e465; ++k) {
          pvol_bc_ait_sol((map_wth(1, i) + k)) = static_cast<double>(ntp(i, 1, k, m));
        } }
        pvol_bc_ait_sol((map_wth(1, i) + 0)) = pvol_bc_ait_sol((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c429), std::string(fldname_pvol_om_ait_sol))) {
      { const int _e466 = seg_len;
      for (i = 1; i <= _e466; ++i) {
        { const int _e467 = nlayers;
        for (k = 1; k <= _e467; ++k) {
          pvol_om_ait_sol((map_wth(1, i) + k)) = static_cast<double>(ntp(i, 1, k, m));
        } }
        pvol_om_ait_sol((map_wth(1, i) + 0)) = pvol_om_ait_sol((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c429), std::string(fldname_pvol_wat_ait_sol))) {
      { const int _e468 = seg_len;
      for (i = 1; i <= _e468; ++i) {
        { const int _e469 = nlayers;
        for (k = 1; k <= _e469; ++k) {
          pvol_wat_ait_sol((map_wth(1, i) + k)) = static_cast<double>(ntp(i, 1, k, m));
        } }
        pvol_wat_ait_sol((map_wth(1, i) + 0)) = pvol_wat_ait_sol((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c429), std::string(fldname_pvol_su_acc_sol))) {
      { const int _e470 = seg_len;
      for (i = 1; i <= _e470; ++i) {
        { const int _e471 = nlayers;
        for (k = 1; k <= _e471; ++k) {
          pvol_su_acc_sol((map_wth(1, i) + k)) = static_cast<double>(ntp(i, 1, k, m));
        } }
        pvol_su_acc_sol((map_wth(1, i) + 0)) = pvol_su_acc_sol((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c429), std::string(fldname_pvol_bc_acc_sol))) {
      { const int _e472 = seg_len;
      for (i = 1; i <= _e472; ++i) {
        { const int _e473 = nlayers;
        for (k = 1; k <= _e473; ++k) {
          pvol_bc_acc_sol((map_wth(1, i) + k)) = static_cast<double>(ntp(i, 1, k, m));
        } }
        pvol_bc_acc_sol((map_wth(1, i) + 0)) = pvol_bc_acc_sol((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c429), std::string(fldname_pvol_om_acc_sol))) {
      { const int _e474 = seg_len;
      for (i = 1; i <= _e474; ++i) {
        { const int _e475 = nlayers;
        for (k = 1; k <= _e475; ++k) {
          pvol_om_acc_sol((map_wth(1, i) + k)) = static_cast<double>(ntp(i, 1, k, m));
        } }
        pvol_om_acc_sol((map_wth(1, i) + 0)) = pvol_om_acc_sol((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c429), std::string(fldname_pvol_ss_acc_sol))) {
      { const int _e476 = seg_len;
      for (i = 1; i <= _e476; ++i) {
        { const int _e477 = nlayers;
        for (k = 1; k <= _e477; ++k) {
          pvol_ss_acc_sol((map_wth(1, i) + k)) = static_cast<double>(ntp(i, 1, k, m));
        } }
        pvol_ss_acc_sol((map_wth(1, i) + 0)) = pvol_ss_acc_sol((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c429), std::string(fldname_pvol_du_acc_sol))) {
    }
    else if (fstreq(std::string(_c429), std::string(fldname_pvol_wat_acc_sol))) {
      { const int _e478 = seg_len;
      for (i = 1; i <= _e478; ++i) {
        { const int _e479 = nlayers;
        for (k = 1; k <= _e479; ++k) {
          pvol_wat_acc_sol((map_wth(1, i) + k)) = static_cast<double>(ntp(i, 1, k, m));
        } }
        pvol_wat_acc_sol((map_wth(1, i) + 0)) = pvol_wat_acc_sol((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c429), std::string(fldname_pvol_su_cor_sol))) {
      { const int _e480 = seg_len;
      for (i = 1; i <= _e480; ++i) {
        { const int _e481 = nlayers;
        for (k = 1; k <= _e481; ++k) {
          pvol_su_cor_sol((map_wth(1, i) + k)) = static_cast<double>(ntp(i, 1, k, m));
        } }
        pvol_su_cor_sol((map_wth(1, i) + 0)) = pvol_su_cor_sol((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c429), std::string(fldname_pvol_bc_cor_sol))) {
      { const int _e482 = seg_len;
      for (i = 1; i <= _e482; ++i) {
        { const int _e483 = nlayers;
        for (k = 1; k <= _e483; ++k) {
          pvol_bc_cor_sol((map_wth(1, i) + k)) = static_cast<double>(ntp(i, 1, k, m));
        } }
        pvol_bc_cor_sol((map_wth(1, i) + 0)) = pvol_bc_cor_sol((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c429), std::string(fldname_pvol_om_cor_sol))) {
      { const int _e484 = seg_len;
      for (i = 1; i <= _e484; ++i) {
        { const int _e485 = nlayers;
        for (k = 1; k <= _e485; ++k) {
          pvol_om_cor_sol((map_wth(1, i) + k)) = static_cast<double>(ntp(i, 1, k, m));
        } }
        pvol_om_cor_sol((map_wth(1, i) + 0)) = pvol_om_cor_sol((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c429), std::string(fldname_pvol_ss_cor_sol))) {
      { const int _e486 = seg_len;
      for (i = 1; i <= _e486; ++i) {
        { const int _e487 = nlayers;
        for (k = 1; k <= _e487; ++k) {
          pvol_ss_cor_sol((map_wth(1, i) + k)) = static_cast<double>(ntp(i, 1, k, m));
        } }
        pvol_ss_cor_sol((map_wth(1, i) + 0)) = pvol_ss_cor_sol((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c429), std::string(fldname_pvol_du_cor_sol))) {
    }
    else if (fstreq(std::string(_c429), std::string(fldname_pvol_wat_cor_sol))) {
      { const int _e488 = seg_len;
      for (i = 1; i <= _e488; ++i) {
        { const int _e489 = nlayers;
        for (k = 1; k <= _e489; ++k) {
          pvol_wat_cor_sol((map_wth(1, i) + k)) = static_cast<double>(ntp(i, 1, k, m));
        } }
        pvol_wat_cor_sol((map_wth(1, i) + 0)) = pvol_wat_cor_sol((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c429), std::string(fldname_pvol_bc_ait_ins))) {
      { const int _e490 = seg_len;
      for (i = 1; i <= _e490; ++i) {
        { const int _e491 = nlayers;
        for (k = 1; k <= _e491; ++k) {
          pvol_bc_ait_ins((map_wth(1, i) + k)) = static_cast<double>(ntp(i, 1, k, m));
        } }
        pvol_bc_ait_ins((map_wth(1, i) + 0)) = pvol_bc_ait_ins((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c429), std::string(fldname_pvol_om_ait_ins))) {
      { const int _e492 = seg_len;
      for (i = 1; i <= _e492; ++i) {
        { const int _e493 = nlayers;
        for (k = 1; k <= _e493; ++k) {
          pvol_om_ait_ins((map_wth(1, i) + k)) = static_cast<double>(ntp(i, 1, k, m));
        } }
        pvol_om_ait_ins((map_wth(1, i) + 0)) = pvol_om_ait_ins((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c429), std::string(fldname_pvol_du_acc_ins))) {
      { const int _e494 = seg_len;
      for (i = 1; i <= _e494; ++i) {
        { const int _e495 = nlayers;
        for (k = 1; k <= _e495; ++k) {
          pvol_du_acc_ins((map_wth(1, i) + k)) = static_cast<double>(ntp(i, 1, k, m));
        } }
        pvol_du_acc_ins((map_wth(1, i) + 0)) = pvol_du_acc_ins((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c429), std::string(fldname_pvol_du_cor_ins))) {
      { const int _e496 = seg_len;
      for (i = 1; i <= _e496; ++i) {
        { const int _e497 = nlayers;
        for (k = 1; k <= _e497; ++k) {
          pvol_du_cor_ins((map_wth(1, i) + k)) = static_cast<double>(ntp(i, 1, k, m));
        } }
        pvol_du_cor_ins((map_wth(1, i) + 0)) = pvol_du_cor_ins((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c429), std::string(fldname_no2))) {
      { const int _e820f = seg_len;
      for (i = 1; i <= _e820f; ++i) {
        { const int _e821f = nlayers;
        for (k = 1; k <= _e821f; ++k) {
          no2((map_wth(1, i) + k)) = static_cast<double>(ntp(i, 1, k, m));
        } }
        no2((map_wth(1, i) + 0)) = no2((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c429), std::string(fldname_bro))) {
      { const int _e822f = seg_len;
      for (i = 1; i <= _e822f; ++i) {
        { const int _e823f = nlayers;
        for (k = 1; k <= _e823f; ++k) {
          bro((map_wth(1, i) + k)) = static_cast<double>(ntp(i, 1, k, m));
        } }
        bro((map_wth(1, i) + 0)) = bro((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c429), std::string(fldname_hcl))) {
      { const int _e824f = seg_len;
      for (i = 1; i <= _e824f; ++i) {
        { const int _e825f = nlayers;
        for (k = 1; k <= _e825f; ++k) {
          hcl((map_wth(1, i) + k)) = static_cast<double>(ntp(i, 1, k, m));
        } }
        hcl((map_wth(1, i) + 0)) = hcl((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c429), std::string(fldname_o1d))) {
      { const int _e826f = seg_len;
      for (i = 1; i <= _e826f; ++i) {
        { const int _e827f = nlayers;
        for (k = 1; k <= _e827f; ++k) {
          o1d((map_wth(1, i) + k)) = static_cast<double>(ntp(i, 1, k, m));
        } }
        o1d((map_wth(1, i) + 0)) = o1d((map_wth(1, i) + 1));
      } }
    }
    else if (fstreq(std::string(_c429), std::string(fldname_meoo))) {
      throw std::runtime_error("aerosol_ukca_code: lines 5756-5762 not ported (not run in the BOMEX reference)");
    }
    else if (fstreq(std::string(_c429), std::string(fldname_etoo))) {
      throw std::runtime_error("aerosol_ukca_code: lines 5764-5770 not ported (not run in the BOMEX reference)");
    }
    else if (fstreq(std::string(_c429), std::string(fldname_meco3))) {
      throw std::runtime_error("aerosol_ukca_code: lines 5772-5778 not ported (not run in the BOMEX reference)");
    }
    else if (fstreq(std::string(_c429), std::string(fldname_n_proo))) {
      throw std::runtime_error("aerosol_ukca_code: lines 5780-5786 not ported (not run in the BOMEX reference)");
    }
    else if (fstreq(std::string(_c429), std::string(fldname_i_proo))) {
      throw std::runtime_error("aerosol_ukca_code: lines 5788-5794 not ported (not run in the BOMEX reference)");
    }
    else if (fstreq(std::string(_c429), std::string(fldname_etco3))) {
      throw std::runtime_error("aerosol_ukca_code: lines 5796-5802 not ported (not run in the BOMEX reference)");
    }
    else if (fstreq(std::string(_c429), std::string(fldname_mecoch2oo))) {
      throw std::runtime_error("aerosol_ukca_code: lines 5804-5810 not ported (not run in the BOMEX reference)");
    }
    else if (fstreq(std::string(_c429), std::string(fldname_macro2))) {
      throw std::runtime_error("aerosol_ukca_code: lines 5812-5818 not ported (not run in the BOMEX reference)");
    }
    else if (fstreq(std::string(_c429), std::string(fldname_iso2))) {
      { const int _e498 = seg_len;
      for (i = 1; i <= _e498; ++i) {
        throw std::runtime_error("aerosol_ukca_code: lines 5821-5825 not ported (not run in the BOMEX reference)");
      } }
    }
    }
  } }
  ntp = decltype(ntp)();
  tracer = decltype(tracer)();
  { const int _e499 = n_req_ukca_diags_3d;
  for (m = 1; m <= _e499; ++m) {
    if ((idiag_status_3d(m) == ukca_diag_status_inactive)) continue;
    { const int _e500 = seg_len;
    for (i = 1; i <= _e500; ++i) {
      throw std::runtime_error("aerosol_ukca_code: lines 5838-5841 not ported (not run in the BOMEX reference)");
    } }
  } }
  diag_fullht_real = decltype(diag_fullht_real)();
}

}  // namespace lfric::physics::uk
