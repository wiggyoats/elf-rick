// aerosol_ukca_kernel_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/aerosol_ukca_kernel_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/constants_mod.hpp"
#include "physics/um/modules/conversions_mod.hpp"
#include "physics/jules/modules/jules_control_init_mod.hpp"
#include "physics/ukca/modules/um_ukca_init_mod.hpp"
#include "physics/ukca/modules/chemistry_config_mod.hpp"
#include "physics/um/modules/nlsizes_namelist_mod.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"
#include "physics/jules/modules/jules_surface_types_mod.hpp"
#include "physics/jules/modules/jules_surface_mod.hpp"
#include "physics/jules/modules/jules_sea_seaice_mod.hpp"
#include "physics/jules/modules/jules_urban_mod.hpp"
#include "physics/ukca/modules/ancil_info.hpp"
#include "physics/jules/modules/theta_field_sizes_mod.hpp"
#include "physics/ukca/modules/ukca_diagnostics_type_mod.hpp"
#include "physics/ukca/gen/atmos_ukca_humidity_mod.hpp"
#include "physics/ukca/gen/ancil_info.hpp"
#include "physics/ukca/gen/urban_param_mod.hpp"
#include "physics/ukca/gen/tilepts_jls.hpp"
#include "physics/ukca/gen/sparm_jls_mod.hpp"
#include "physics/ukca/gen/ukca_step_control_mod.hpp"

namespace lfric::physics::uk {

// aerosol_ukca_code (aerosol_ukca_kernel_mod.f90 lines 666-5846)
void aerosol_ukca_code(int nlayers, int seg_len, double* o3p_p, double* o1d_p, double* o3_p, double* n_p, double* no_p, double* no3_p, double* lumped_n_p, double* no2_p, double* n2o5_p, double* ho2no2_p, double* hono2_p, double* h2o2_p, double* ch4_p, double* co_p, double* hcho_p, double* meoo_p, double* meooh_p, double* h_p, double* oh_p, double* ho2_p, double* cl_p, double* cl2o2_p, double* clo_p, double* oclo_p, double* br_p, double* lumped_br_p, double* bro_p, double* brcl_p, double* brono2_p, double* n2o_p, double* lumped_cl_p, double* hcl_p, double* hocl_p, double* hbr_p, double* hobr_p, double* clono2_p, double* cfcl3_p, double* cf2cl2_p, double* mebr_p, double* hono_p, double* c2h6_p, double* etoo_p, double* etooh_p, double* mecho_p, double* meco3_p, double* pan_p, double* c3h8_p, double* n_proo_p, double* i_proo_p, double* n_prooh_p, double* i_prooh_p, double* etcho_p, double* etco3_p, double* me2co_p, double* mecoch2oo_p, double* mecoch2ooh_p, double* ppan_p, double* meono2_p, double* c5h8_p, double* iso2_p, double* isooh_p, double* ison_p, double* macr_p, double* macro2_p, double* macrooh_p, double* mpan_p, double* hacet_p, double* mgly_p, double* nald_p, double* hcooh_p, double* meco3h_p, double* meco2h_p, double* h2_p, double* meoh_p, double* msa_p, double* nh3_p, double* cs2_p, double* csul_p, double* h2s_p, double* so3_p, double* passive_o3_p, double* age_of_air_p, double* dms_p, double* so2_p, double* h2so4_p, double* dmso_p, double* monoterpene_p, double* secondary_organic_p, double* n_nuc_sol_p, double* nuc_sol_su_p, double* nuc_sol_om_p, double* n_ait_sol_p, double* ait_sol_su_p, double* ait_sol_bc_p, double* ait_sol_om_p, double* n_acc_sol_p, double* acc_sol_su_p, double* acc_sol_bc_p, double* acc_sol_om_p, double* acc_sol_ss_p, double* n_cor_sol_p, double* cor_sol_su_p, double* cor_sol_bc_p, double* cor_sol_om_p, double* cor_sol_ss_p, double* n_ait_ins_p, double* ait_ins_bc_p, double* ait_ins_om_p, double* n_acc_ins_p, double* acc_ins_du_p, double* n_cor_ins_p, double* cor_ins_du_p, double* cloud_drop_no_conc_p, double* drydp_ait_sol_p, double* drydp_acc_sol_p, double* drydp_cor_sol_p, double* drydp_ait_ins_p, double* drydp_acc_ins_p, double* drydp_cor_ins_p, double* wetdp_ait_sol_p, double* wetdp_acc_sol_p, double* wetdp_cor_sol_p, double* rhopar_ait_sol_p, double* rhopar_acc_sol_p, double* rhopar_cor_sol_p, double* rhopar_ait_ins_p, double* rhopar_acc_ins_p, double* rhopar_cor_ins_p, double* pvol_wat_ait_sol_p, double* pvol_wat_acc_sol_p, double* pvol_wat_cor_sol_p, double* pvol_su_ait_sol_p, double* pvol_bc_ait_sol_p, double* pvol_om_ait_sol_p, double* pvol_su_acc_sol_p, double* pvol_bc_acc_sol_p, double* pvol_om_acc_sol_p, double* pvol_ss_acc_sol_p, double* pvol_su_cor_sol_p, double* pvol_bc_cor_sol_p, double* pvol_om_cor_sol_p, double* pvol_ss_cor_sol_p, double* pvol_bc_ait_ins_p, double* pvol_om_ait_ins_p, double* pvol_du_acc_ins_p, double* pvol_du_cor_ins_p, double* diagnostics_fullht_real_p, int n_req_ukca_diags_3d, int timestep_number, int current_time_year, int current_time_month, int current_time_day, int current_time_hour, int current_time_minute, int current_time_second, int current_time_daynum, int previous_time_year, int previous_time_month, int previous_time_day, int previous_time_hour, int previous_time_minute, int previous_time_second, int previous_time_daynum, double atmospheric_ccl4, double atmospheric_cfc113, double atmospheric_cfc114, double atmospheric_cfc115, double atmospheric_cfc11, double atmospheric_cfc12, double atmospheric_ch2br2, double atmospheric_chbr3, double atmospheric_ch4, double atmospheric_co2, double atmospheric_csul, double atmospheric_h1202, double atmospheric_h1211, double atmospheric_h1301, double atmospheric_h2, double atmospheric_h2402, double atmospheric_hfc125, double atmospheric_hfc134a, double atmospheric_hcfc141b, double atmospheric_hcfc142b, double atmospheric_hcfc22, double atmospheric_mebr, double atmospheric_meccl3, double atmospheric_mecl, double atmospheric_n2, double atmospheric_n2o, double atmospheric_o2, double* theta_wth_p, double* exner_in_w3_p, double* exner_in_wth_p, double* u3_in_wth_p, double* m_v_n_p, double* m_cl_n_p, double* m_cf_n_p, double* height_w3_p, double* wetrho_in_wth_p, double* detj_shifted_p, double* height_wth_p, double* ls_rain_3d_p, double* ls_snow_3d_p, double* autoconv_p, double* accretion_p, double* rim_cry_p, double* rim_agg_p, double* tke_bl_p, double* conv_rain_3d_p, double* conv_snow_3d_p, double* conv_cloud_amount_p, double* area_cloud_frac_p, double* cf_bulk_p, double* cf_liq_p, double* tile_fraction_p, double* tile_temperature_p, double* tile_heat_flux_p, double* gc_tile_p, double* leaf_area_index_p, double* canopy_height_p, double* soil_moisture_p, double* latitude_p, double* longitude_p, double* grid_surf_area_p, double* sin_stellar_declination_rts_p, double* stellar_eqn_of_time_rts_p, double* soil_roughness_p, double* z0m_p, double* urbztm_p, double* ustar_p, double* wspd10m_p, double* chloro_sea_p, double* zh_p, double* wetrho_in_w3_p, double* rhokh_bl_p, double* rdz_tq_bl_p, double* dtrdz_tq_bl_p, double* zhsc_p, double* conv_cloud_lwp_p, double* surf_albedo_p, double* conv_cloud_base_p, double* conv_cloud_top_p, int* level_ent_p, int* level_ent_dsc_p, double* ent_we_lim_p, double* ent_t_frac_p, double* ent_zrzi_p, double* ent_we_lim_dsc_p, double* ent_t_frac_dsc_p, double* ent_zrzi_dsc_p, double* h2o2_limit_p, double* dms_conc_ocean_p, double* dust_flux_p, double* surf_wetness_p, double* emiss_c2h6_p, double* emiss_c3h8_p, double* emiss_c5h8_p, double* emiss_ch4_p, double* emiss_co_p, double* emiss_hcho_p, double* emiss_me2co_p, double* emiss_mecho_p, double* emiss_meoh_p, double* emiss_nh3_p, double* emiss_no_p, double* emiss_bc_biofuel_p, double* emiss_bc_biomass_high_p, double* emiss_bc_biomass_low_p, double* emiss_bc_fossil_p, double* emiss_dms_land_p, double* emiss_monoterp_p, double* emiss_om_biofuel_p, double* emiss_om_biomass_high_p, double* emiss_om_biomass_low_p, double* emiss_om_fossil_p, double* emiss_so2_high_p, double* emiss_so2_low_p, double* emiss_no_aircrft_p, double* emiss_bc_biomass_p, double* emiss_om_biomass_p, double* emiss_so2_nat_p, double* photol_rates_p, int ndf_wth, int undf_wth, int* map_wth_p, int ndf_wdiag, int undf_wdiag, int* map_wdiag_p, int ndf_w3, int undf_w3, int* map_w3_p, int ndf_tile, int undf_tile, int* map_tile_p, int ndf_pft, int undf_pft, int* map_pft_p, int ndf_soil, int undf_soil, int* map_soil_p, int ndf_2d, int undf_2d, int* map_2d_p, int ndf_ent, int undf_ent, int* map_ent_p, int ndf_dust, int undf_dust, int* map_dust_p, int ndf_nphot, int undf_nphot, int* map_nphot_p) {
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
    if (_c2 == fldname_o3p) {
      throw std::runtime_error("aerosol_ukca_code: lines 1771-1776 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_o3) {
      throw std::runtime_error("aerosol_ukca_code: lines 1778-1783 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_n) {
      throw std::runtime_error("aerosol_ukca_code: lines 1785-1790 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_no) {
      throw std::runtime_error("aerosol_ukca_code: lines 1792-1797 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_no3) {
      throw std::runtime_error("aerosol_ukca_code: lines 1799-1804 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_lumped_n) {
      throw std::runtime_error("aerosol_ukca_code: lines 1806-1811 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_n2o5) {
      throw std::runtime_error("aerosol_ukca_code: lines 1813-1818 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_ho2no2) {
      throw std::runtime_error("aerosol_ukca_code: lines 1820-1825 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_hono2) {
      throw std::runtime_error("aerosol_ukca_code: lines 1827-1832 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_h2o2) {
      throw std::runtime_error("aerosol_ukca_code: lines 1834-1839 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_ch4) {
      throw std::runtime_error("aerosol_ukca_code: lines 1841-1846 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_co) {
      throw std::runtime_error("aerosol_ukca_code: lines 1848-1853 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_hcho) {
      throw std::runtime_error("aerosol_ukca_code: lines 1855-1860 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_meoo) {
      throw std::runtime_error("aerosol_ukca_code: lines 1862-1867 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_meooh) {
      throw std::runtime_error("aerosol_ukca_code: lines 1869-1874 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_h) {
      throw std::runtime_error("aerosol_ukca_code: lines 1876-1881 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_ch2o) {
      throw std::runtime_error("aerosol_ukca_code: lines 1884-1889 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_oh) {
      throw std::runtime_error("aerosol_ukca_code: lines 1891-1896 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_ho2) {
      throw std::runtime_error("aerosol_ukca_code: lines 1898-1903 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_cl) {
      throw std::runtime_error("aerosol_ukca_code: lines 1905-1910 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_cl2o2) {
      throw std::runtime_error("aerosol_ukca_code: lines 1912-1917 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_clo) {
      throw std::runtime_error("aerosol_ukca_code: lines 1919-1924 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_oclo) {
      throw std::runtime_error("aerosol_ukca_code: lines 1926-1931 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_br) {
      throw std::runtime_error("aerosol_ukca_code: lines 1933-1938 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_lumped_br) {
      throw std::runtime_error("aerosol_ukca_code: lines 1940-1945 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_brcl) {
      throw std::runtime_error("aerosol_ukca_code: lines 1947-1952 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_brono2) {
      throw std::runtime_error("aerosol_ukca_code: lines 1954-1959 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_n2o) {
      throw std::runtime_error("aerosol_ukca_code: lines 1961-1966 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_lumped_cl) {
      throw std::runtime_error("aerosol_ukca_code: lines 1968-1973 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_hocl) {
      throw std::runtime_error("aerosol_ukca_code: lines 1975-1980 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_hbr) {
      throw std::runtime_error("aerosol_ukca_code: lines 1982-1987 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_hobr) {
      throw std::runtime_error("aerosol_ukca_code: lines 1989-1994 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_clono2) {
      throw std::runtime_error("aerosol_ukca_code: lines 1996-2001 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_cfcl3) {
      throw std::runtime_error("aerosol_ukca_code: lines 2003-2008 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_cf2cl2) {
      throw std::runtime_error("aerosol_ukca_code: lines 2010-2015 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_mebr) {
      throw std::runtime_error("aerosol_ukca_code: lines 2017-2022 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_hono) {
      throw std::runtime_error("aerosol_ukca_code: lines 2024-2029 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_c2h6) {
      throw std::runtime_error("aerosol_ukca_code: lines 2031-2036 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_etoo) {
      throw std::runtime_error("aerosol_ukca_code: lines 2038-2043 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_etooh) {
      throw std::runtime_error("aerosol_ukca_code: lines 2045-2050 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_mecho) {
      throw std::runtime_error("aerosol_ukca_code: lines 2052-2057 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_meco3) {
      throw std::runtime_error("aerosol_ukca_code: lines 2059-2064 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_pan) {
      throw std::runtime_error("aerosol_ukca_code: lines 2066-2071 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_c3h8) {
      throw std::runtime_error("aerosol_ukca_code: lines 2073-2078 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_n_proo) {
      throw std::runtime_error("aerosol_ukca_code: lines 2080-2085 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_i_proo) {
      throw std::runtime_error("aerosol_ukca_code: lines 2087-2092 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_n_prooh) {
      throw std::runtime_error("aerosol_ukca_code: lines 2094-2099 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_i_prooh) {
      throw std::runtime_error("aerosol_ukca_code: lines 2101-2106 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_etcho) {
      throw std::runtime_error("aerosol_ukca_code: lines 2108-2113 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_etco3) {
      throw std::runtime_error("aerosol_ukca_code: lines 2115-2120 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_me2co) {
      throw std::runtime_error("aerosol_ukca_code: lines 2122-2127 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_mecoch2oo) {
      throw std::runtime_error("aerosol_ukca_code: lines 2129-2134 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_mecoch2ooh) {
      throw std::runtime_error("aerosol_ukca_code: lines 2136-2141 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_ppan) {
      throw std::runtime_error("aerosol_ukca_code: lines 2143-2148 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_meono2) {
      throw std::runtime_error("aerosol_ukca_code: lines 2150-2155 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_c5h8) {
      throw std::runtime_error("aerosol_ukca_code: lines 2157-2162 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_iso2) {
      throw std::runtime_error("aerosol_ukca_code: lines 2164-2169 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_isooh) {
      throw std::runtime_error("aerosol_ukca_code: lines 2171-2176 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_ison) {
      throw std::runtime_error("aerosol_ukca_code: lines 2178-2183 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_macr) {
      throw std::runtime_error("aerosol_ukca_code: lines 2185-2190 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_macrooh) {
      throw std::runtime_error("aerosol_ukca_code: lines 2192-2197 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_macro2) {
      throw std::runtime_error("aerosol_ukca_code: lines 2199-2204 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_mpan) {
      throw std::runtime_error("aerosol_ukca_code: lines 2206-2211 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_hacet) {
      throw std::runtime_error("aerosol_ukca_code: lines 2213-2218 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_mgly) {
      throw std::runtime_error("aerosol_ukca_code: lines 2220-2225 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_nald) {
      throw std::runtime_error("aerosol_ukca_code: lines 2227-2232 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_hcooh) {
      throw std::runtime_error("aerosol_ukca_code: lines 2234-2239 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_meco3h) {
      throw std::runtime_error("aerosol_ukca_code: lines 2241-2246 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_meco2h) {
      throw std::runtime_error("aerosol_ukca_code: lines 2248-2253 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_h2) {
      throw std::runtime_error("aerosol_ukca_code: lines 2255-2260 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_meoh) {
      throw std::runtime_error("aerosol_ukca_code: lines 2262-2267 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_msa) {
      throw std::runtime_error("aerosol_ukca_code: lines 2269-2274 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_nh3) {
      throw std::runtime_error("aerosol_ukca_code: lines 2276-2281 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_cs2) {
      throw std::runtime_error("aerosol_ukca_code: lines 2283-2288 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_csul) {
      throw std::runtime_error("aerosol_ukca_code: lines 2290-2295 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_h2s) {
      throw std::runtime_error("aerosol_ukca_code: lines 2297-2302 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_so3) {
      throw std::runtime_error("aerosol_ukca_code: lines 2304-2309 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_passive_o3) {
      throw std::runtime_error("aerosol_ukca_code: lines 2311-2316 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_age_of_air) {
      throw std::runtime_error("aerosol_ukca_code: lines 2318-2323 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_dms) {
      throw std::runtime_error("aerosol_ukca_code: lines 2325-2330 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_so2) {
      throw std::runtime_error("aerosol_ukca_code: lines 2332-2337 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_h2so4) {
      throw std::runtime_error("aerosol_ukca_code: lines 2339-2344 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_dmso) {
      throw std::runtime_error("aerosol_ukca_code: lines 2346-2351 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_monoterpene) {
      throw std::runtime_error("aerosol_ukca_code: lines 2353-2358 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_secondary_organic) {
      throw std::runtime_error("aerosol_ukca_code: lines 2360-2365 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_n_nuc_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 2367-2372 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_nuc_sol_su) {
      throw std::runtime_error("aerosol_ukca_code: lines 2374-2379 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_nuc_sol_om) {
      throw std::runtime_error("aerosol_ukca_code: lines 2381-2386 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_n_ait_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 2388-2393 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_ait_sol_su) {
      throw std::runtime_error("aerosol_ukca_code: lines 2395-2400 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_ait_sol_bc) {
      throw std::runtime_error("aerosol_ukca_code: lines 2402-2407 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_ait_sol_om) {
      throw std::runtime_error("aerosol_ukca_code: lines 2409-2414 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_n_acc_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 2416-2421 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_acc_sol_su) {
      throw std::runtime_error("aerosol_ukca_code: lines 2423-2428 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_acc_sol_bc) {
      throw std::runtime_error("aerosol_ukca_code: lines 2430-2435 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_acc_sol_om) {
      throw std::runtime_error("aerosol_ukca_code: lines 2437-2442 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_acc_sol_ss) {
      throw std::runtime_error("aerosol_ukca_code: lines 2444-2449 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_acc_sol_du) {
      throw std::runtime_error("aerosol_ukca_code: lines 2451-2455 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_n_cor_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 2457-2462 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_cor_sol_su) {
      throw std::runtime_error("aerosol_ukca_code: lines 2464-2469 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_cor_sol_bc) {
      throw std::runtime_error("aerosol_ukca_code: lines 2471-2476 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_cor_sol_om) {
      throw std::runtime_error("aerosol_ukca_code: lines 2478-2483 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_cor_sol_ss) {
      throw std::runtime_error("aerosol_ukca_code: lines 2485-2490 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_cor_sol_du) {
      throw std::runtime_error("aerosol_ukca_code: lines 2492-2496 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_n_ait_ins) {
      throw std::runtime_error("aerosol_ukca_code: lines 2498-2503 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_ait_ins_bc) {
      throw std::runtime_error("aerosol_ukca_code: lines 2505-2510 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_ait_ins_om) {
      throw std::runtime_error("aerosol_ukca_code: lines 2512-2517 not ported (not run in the BOMEX reference)");
    }
    else if (_c2 == fldname_n_acc_ins) {
      { const int _e3 = seg_len;
      for (i = 1; i <= _e3; ++i) {
        { const int _e4 = nlayers;
        for (k = 1; k <= _e4; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(n_acc_ins((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (_c2 == fldname_acc_ins_du) {
      { const int _e5 = seg_len;
      for (i = 1; i <= _e5; ++i) {
        { const int _e6 = nlayers;
        for (k = 1; k <= _e6; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(acc_ins_du((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (_c2 == fldname_n_cor_ins) {
      { const int _e7 = seg_len;
      for (i = 1; i <= _e7; ++i) {
        { const int _e8 = nlayers;
        for (k = 1; k <= _e8; ++k) {
          tracer(i, 1, k, m) = static_cast<double>(n_cor_ins((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (_c2 == fldname_cor_ins_du) {
      { const int _e9 = seg_len;
      for (i = 1; i <= _e9; ++i) {
        { const int _e10 = nlayers;
        for (k = 1; k <= _e10; ++k) {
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
  { const int _e11 = m_fields;
  for (m = 1; m <= _e11; ++m) {
    { const auto _c12 = ntp_names(m);
    if (_c12 == fldname_cloud_drop_no_conc) {
      throw std::runtime_error("aerosol_ukca_code: lines 2560-2565 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_surfarea) {
    }
    else if (_c12 == fldname_drydp_ait_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 2571-2576 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_drydp_acc_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 2578-2583 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_drydp_cor_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 2585-2590 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_drydp_ait_ins) {
      throw std::runtime_error("aerosol_ukca_code: lines 2592-2597 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_drydp_acc_ins) {
      throw std::runtime_error("aerosol_ukca_code: lines 2599-2604 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_drydp_cor_ins) {
      throw std::runtime_error("aerosol_ukca_code: lines 2606-2611 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_wetdp_ait_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 2613-2618 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_wetdp_acc_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 2620-2625 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_wetdp_cor_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 2627-2632 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_rhopar_ait_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 2634-2639 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_rhopar_acc_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 2641-2646 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_rhopar_cor_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 2648-2653 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_rhopar_ait_ins) {
      throw std::runtime_error("aerosol_ukca_code: lines 2655-2660 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_rhopar_acc_ins) {
      throw std::runtime_error("aerosol_ukca_code: lines 2662-2667 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_rhopar_cor_ins) {
      throw std::runtime_error("aerosol_ukca_code: lines 2669-2674 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_pvol_su_ait_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 2676-2681 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_pvol_bc_ait_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 2683-2688 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_pvol_om_ait_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 2690-2695 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_pvol_wat_ait_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 2697-2702 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_pvol_su_acc_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 2704-2709 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_pvol_bc_acc_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 2711-2716 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_pvol_om_acc_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 2718-2723 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_pvol_ss_acc_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 2725-2730 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_pvol_du_acc_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 2732-2736 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_pvol_wat_acc_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 2738-2743 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_pvol_su_cor_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 2745-2750 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_pvol_bc_cor_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 2752-2757 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_pvol_om_cor_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 2759-2764 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_pvol_ss_cor_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 2766-2771 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_pvol_du_cor_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 2773-2777 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_pvol_wat_cor_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 2779-2784 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_pvol_bc_ait_ins) {
      throw std::runtime_error("aerosol_ukca_code: lines 2786-2791 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_pvol_om_ait_ins) {
      throw std::runtime_error("aerosol_ukca_code: lines 2793-2798 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_pvol_du_acc_ins) {
      throw std::runtime_error("aerosol_ukca_code: lines 2800-2805 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_pvol_du_cor_ins) {
      throw std::runtime_error("aerosol_ukca_code: lines 2807-2812 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_no2) {
      throw std::runtime_error("aerosol_ukca_code: lines 2814-2819 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_hcl) {
      throw std::runtime_error("aerosol_ukca_code: lines 2821-2826 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_bro) {
      throw std::runtime_error("aerosol_ukca_code: lines 2828-2833 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_o1d) {
      throw std::runtime_error("aerosol_ukca_code: lines 2835-2840 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_meoo) {
      throw std::runtime_error("aerosol_ukca_code: lines 2843-2848 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_meco3) {
      throw std::runtime_error("aerosol_ukca_code: lines 2850-2855 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_etoo) {
      throw std::runtime_error("aerosol_ukca_code: lines 2857-2862 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_iso2) {
      throw std::runtime_error("aerosol_ukca_code: lines 2864-2869 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_n_proo) {
      throw std::runtime_error("aerosol_ukca_code: lines 2871-2876 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_i_proo) {
      throw std::runtime_error("aerosol_ukca_code: lines 2878-2883 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_etco3) {
      throw std::runtime_error("aerosol_ukca_code: lines 2885-2890 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_mecoch2oo) {
      throw std::runtime_error("aerosol_ukca_code: lines 2892-2897 not ported (not run in the BOMEX reference)");
    }
    else if (_c12 == fldname_macro2) {
      throw std::runtime_error("aerosol_ukca_code: lines 2899-2904 not ported (not run in the BOMEX reference)");
    }
    else {
    }
    }
  } }
  { const int _e13 = seg_len;
  for (i = 1; i <= _e13; ++i) {
    { const int _e14 = nlayers;
    for (k = 0; k <= _e14; ++k) {
      r_theta_levels(i, 1, k) = (static_cast<double>(height_wth((map_wth(1, i) + k))) + planet_radius);
    } }
  } }
  { const int _e15 = seg_len;
  for (i = 1; i <= _e15; ++i) {
    { const int _e16 = nlayers;
    for (k = 1; k <= _e16; ++k) {
      r_rho_levels(i, 1, k) = (static_cast<double>(height_w3(((map_w3(1, i) + k) - 1))) + planet_radius);
    } }
  } }
  l_req_p_theta_lev = false;
  l_req_rel_humid = false;
  l_req_rel_humid_clear_sky = false;
  l_req_svp = false;
  l_req_grid_vol = false;
  { const int _e17 = env_names_fullht_real.size();
  for (m = 1; m <= _e17; ++m) {
    { const auto _c18 = env_names_fullht_real(m);
    if (_c18 == fldname_p_theta_lev) {
      l_req_p_theta_lev = true;
    }
    else if (_c18 == fldname_rel_humid) {
      l_req_rel_humid = true;
    }
    else if (_c18 == fldname_rel_humid_clear_sky) {
      l_req_rel_humid_clear_sky = true;
    }
    else if (_c18 == fldname_svp) {
      l_req_svp = true;
    }
    else if (_c18 == fldname_grid_volume || _c18 == fldname_grid_airmass) {
      l_req_grid_vol = true;
    }
    }
  } }
  if (l_req_grid_vol) {
    throw std::runtime_error("aerosol_ukca_code: lines 2960-2966 not ported (not run in the BOMEX reference)");
  }
  if ((((l_req_p_theta_lev || l_req_rel_humid) || l_req_rel_humid_clear_sky) || l_req_svp)) {
    p_theta_lev = A3<double>(1, seg_len, 1, 1, 1, nlayers);
    { const int _e19 = seg_len;
    for (i = 1; i <= _e19; ++i) {
      { const int _e20 = nlayers;
      for (k = 1; k <= _e20; ++k) {
        p_theta_lev(i, 1, k) = (p_zero * frpow(static_cast<double>(exner_in_wth((map_wth(1, i) + k))), ((1.0 / kappa))));
      } }
    } }
  }
  if (((l_req_rel_humid || l_req_rel_humid_clear_sky) || l_req_svp)) {
    t_theta_lev = A3<double>(1, seg_len, 1, 1, 1, nlayers);
    { const int _e21 = seg_len;
    for (i = 1; i <= _e21; ++i) {
      { const int _e22 = nlayers;
      for (k = 1; k <= _e22; ++k) {
        t_theta_lev(i, 1, k) = (static_cast<double>(exner_in_wth((map_wth(1, i) + k))) * static_cast<double>(theta_wth((map_wth(1, i) + k))));
      } }
    } }
    m_v_n_um = A3<double>(1, seg_len, 1, 1, 1, nlayers);
    { const int _e23 = seg_len;
    for (i = 1; i <= _e23; ++i) {
      { const int _e24 = nlayers;
      for (k = 1; k <= _e24; ++k) {
        m_v_n_um(i, 1, k) = static_cast<double>(m_v_n((map_wth(1, i) + k)));
      } }
    } }
    m_cf_n_um = A3<double>(1, seg_len, 1, 1, 1, nlayers);
    { const int _e25 = seg_len;
    for (i = 1; i <= _e25; ++i) {
      { const int _e26 = nlayers;
      for (k = 1; k <= _e26; ++k) {
        m_cf_n_um(i, 1, k) = static_cast<double>(m_cf_n((map_wth(1, i) + k)));
      } }
    } }
    if (l_req_rel_humid_clear_sky) {
      cf_liq_um = A3<double>(1, seg_len, 1, 1, 1, nlayers);
      { const int _e27 = seg_len;
      for (i = 1; i <= _e27; ++i) {
        { const int _e28 = nlayers;
        for (k = 1; k <= _e28; ++k) {
          cf_liq_um(i, 1, k) = static_cast<double>(cf_liq((map_wth(1, i) + k)));
        } }
      } }
      cf_bulk_um = A3<double>(1, seg_len, 1, 1, 1, nlayers);
      { const int _e29 = seg_len;
      for (i = 1; i <= _e29; ++i) {
        { const int _e30 = nlayers;
        for (k = 1; k <= _e30; ++k) {
          cf_bulk_um(i, 1, k) = static_cast<double>(cf_bulk((map_wth(1, i) + k)));
        } }
      } }
    }
    if (l_req_rel_humid) {
      throw std::runtime_error("aerosol_ukca_code: lines 3031-3031 not ported (not run in the BOMEX reference)");
    }
    if (l_req_rel_humid_clear_sky) {
      rel_humid_clear_sky = A3<double>(1, seg_len, 1, 1, 1, nlayers);
    }
    if (l_req_svp) {
      throw std::runtime_error("aerosol_ukca_code: lines 3039-3039 not ported (not run in the BOMEX reference)");
    }
    atmos_ukca_humidity(seg_len, 1, nlayers, l_req_rel_humid, l_req_rel_humid_clear_sky, l_req_svp, ptr(t_theta_lev), ptr(p_theta_lev), ptr(m_v_n_um), m_cf_n_um, cf_liq_um, cf_bulk_um, rel_humid, rel_humid_clear_sky, svp);
    t_theta_lev = decltype(t_theta_lev)();
    cf_bulk_um = decltype(cf_bulk_um)();
    cf_liq_um = decltype(cf_liq_um)();
    m_cf_n_um = decltype(m_cf_n_um)();
    m_v_n_um = decltype(m_v_n_um)();
  }
  for (int _i31 = 1; _i31 <= seg_len; ++_i31)
    frac_land(_i31) = 0.0;
  { const int _e32 = seg_len;
  for (i = 1; i <= _e32; ++i) {
    { const int _e33 = n_land_tile;
    for (m = 1; m <= _e33; ++m) {
      frac_land(i) = (frac_land(i) + static_cast<double>(tile_fraction(((map_tile(1, i) + m) - 1))));
    } }
  } }
  l_land_any = false;
  n_land_pts = 0;
  { const int _e34 = seg_len;
  for (i = 1; i <= _e34; ++i) {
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
  for (int _i35 = ainfo.land_index.lb(1); _i35 <= ainfo.land_index.ub(1); ++_i35)
    ainfo.land_index(_i35) = 0;
  { const int _e36 = seg_len;
  for (i = 1; i <= _e36; ++i) {
    if ((frac_land(i) > 0.0)) {
      k = (k + 1);
      ainfo.land_index(k) = i;
    }
  } }
  if (l_land_any) {
    { const int _e37 = n_land_pts;
    for (i = 1; i <= _e37; ++i) {
      { const int _e38 = n_land_tile;
      for (m = 1; m <= _e38; ++m) {
        ainfo.frac_surft(i, m) = (static_cast<double>(tile_fraction(((map_tile(1, ainfo.land_index(i)) + m) - 1))) / frac_land(ainfo.land_index(i)));
      } }
    } }
    tilepts(n_land_pts, ptr(ainfo.frac_surft), ptr(ainfo.surft_pts), ptr(ainfo.surft_index), ptr(ainfo.l_lice_point), ptr(ainfo.l_lice_surft));
    { const int _e39 = n_land_pts;
    for (i = 1; i <= _e39; ++i) {
      { const int _e40 = npft;
      for (m = 1; m <= _e40; ++m) {
        lai_pft(i, m) = static_cast<double>(leaf_area_index(((map_pft(1, ainfo.land_index(i)) + m) - 1)));
        canht_pft(i, m) = static_cast<double>(canopy_height(((map_pft(1, ainfo.land_index(i)) + m) - 1)));
      } }
    } }
    { const int _e41 = n_land_pts;
    for (i = 1; i <= _e41; ++i) {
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
  { const int _e42 = m_fields;
  for (m = 1; m <= _e42; ++m) {
    { const auto _c43 = env_names_scalar_real(m);
    if (_c43 == fldname_sin_declination) {
      environ_scalar_real(m) = static_cast<double>(sin_stellar_declination_rts(map_2d(1, 1)));
    }
    else if (_c43 == fldname_equation_of_time) {
      environ_scalar_real(m) = static_cast<double>(stellar_eqn_of_time_rts(map_2d(1, 1)));
    }
    else if (_c43 == fldname_atmos_ccl4) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_ccl4);
    }
    else if (_c43 == fldname_atmos_cfc113) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_cfc113);
    }
    else if (_c43 == fldname_atmos_cfc114) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_cfc114);
    }
    else if (_c43 == fldname_atmos_cfc115) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_cfc115);
    }
    else if (_c43 == fldname_atmos_cfc11) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_cfc11);
    }
    else if (_c43 == fldname_atmos_cfc12) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_cfc12);
    }
    else if (_c43 == fldname_atmos_ch2br2) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_ch2br2);
    }
    else if (_c43 == fldname_atmos_chbr3) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_chbr3);
    }
    else if (_c43 == fldname_atmos_ch4) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_ch4);
    }
    else if (_c43 == fldname_atmos_co2) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_co2);
    }
    else if (_c43 == fldname_atmos_csul) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_csul);
    }
    else if (_c43 == fldname_atmos_h1202) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_h1202);
    }
    else if (_c43 == fldname_atmos_h1211) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_h1211);
    }
    else if (_c43 == fldname_atmos_h1301) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_h1301);
    }
    else if (_c43 == fldname_atmos_h2) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_h2);
    }
    else if (_c43 == fldname_atmos_h2402) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_h2402);
    }
    else if (_c43 == fldname_atmos_hfc125) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_hfc125);
    }
    else if (_c43 == fldname_atmos_hfc134a) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_hfc134a);
    }
    else if (_c43 == fldname_atmos_hcfc141b) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_hcfc141b);
    }
    else if (_c43 == fldname_atmos_hcfc142b) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_hcfc142b);
    }
    else if (_c43 == fldname_atmos_hcfc22) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_hcfc22);
    }
    else if (_c43 == fldname_atmos_mebr) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_mebr);
    }
    else if (_c43 == fldname_atmos_meccl3) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_meccl3);
    }
    else if (_c43 == fldname_atmos_mecl) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_mecl);
    }
    else if (_c43 == fldname_atmos_n2) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_n2);
    }
    else if (_c43 == fldname_atmos_n2o) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_n2o);
    }
    else if (_c43 == fldname_atmos_o2) {
      environ_scalar_real(m) = static_cast<double>(atmospheric_o2);
    }
    else {
    }
    }
  } }
  m_fields = env_names_flat_integer.size();
  environ_flat_integer = A3<int>(1, seg_len, 1, 1, 1, m_fields);
  { const int _e44 = m_fields;
  for (m = 1; m <= _e44; ++m) {
    { const auto _c45 = env_names_flat_integer(m);
    if (_c45 == fldname_kent) {
      { const int _e46 = seg_len;
      for (i = 1; i <= _e46; ++i) {
        environ_flat_integer(i, 1, m) = static_cast<int>(level_ent(map_2d(1, i)));
      } }
    }
    else if (_c45 == fldname_kent_dsc) {
      { const int _e47 = seg_len;
      for (i = 1; i <= _e47; ++i) {
        environ_flat_integer(i, 1, m) = static_cast<int>(level_ent_dsc(map_2d(1, i)));
      } }
    }
    else if (_c45 == fldname_cv_base) {
      { const int _e48 = seg_len;
      for (i = 1; i <= _e48; ++i) {
        environ_flat_integer(i, 1, m) = static_cast<int>(conv_cloud_base(map_2d(1, i)));
      } }
    }
    else if (_c45 == fldname_cv_top) {
      { const int _e49 = seg_len;
      for (i = 1; i <= _e49; ++i) {
        environ_flat_integer(i, 1, m) = static_cast<int>(conv_cloud_top(map_2d(1, i)));
      } }
    }
    else {
    }
    }
  } }
  m_fields = env_names_flat_real.size();
  environ_flat_real = A3<double>(1, seg_len, 1, 1, 1, m_fields);
  { const int _e50 = m_fields;
  for (m = 1; m <= _e50; ++m) {
    { const auto _c51 = env_names_flat_real(m);
    if (_c51 == fldname_latitude) {
      { const int _e52 = seg_len;
      for (i = 1; i <= _e52; ++i) {
        environ_flat_real(i, 1, m) = static_cast<double>((radians_to_degrees * latitude(map_2d(1, i))));
      } }
    }
    else if (_c51 == fldname_longitude) {
      { const int _e53 = seg_len;
      for (i = 1; i <= _e53; ++i) {
        environ_flat_real(i, 1, m) = static_cast<double>((radians_to_degrees * longitude(map_2d(1, i))));
        if ((environ_flat_real(i, 1, m) < 0.0)) {
          environ_flat_real(i, 1, m) = (environ_flat_real(i, 1, m) + 360.0);
        }
      } }
    }
    else if (_c51 == fldname_sin_latitude) {
      { const int _e54 = seg_len;
      for (i = 1; i <= _e54; ++i) {
        environ_flat_real(i, 1, m) = static_cast<double>(std::sin(latitude(map_2d(1, i))));
      } }
    }
    else if (_c51 == fldname_cos_latitude) {
      { const int _e55 = seg_len;
      for (i = 1; i <= _e55; ++i) {
        environ_flat_real(i, 1, m) = static_cast<double>(std::cos(latitude(map_2d(1, i))));
      } }
    }
    else if (_c51 == fldname_tan_latitude) {
      { const int _e56 = seg_len;
      for (i = 1; i <= _e56; ++i) {
        environ_flat_real(i, 1, m) = static_cast<double>(std::tan(latitude(map_2d(1, i))));
      } }
    }
    else if (_c51 == fldname_frac_seaice) {
      for (int _i57 = 1; _i57 <= seg_len; ++_i57)
        frac_sea(_i57) = 0.0;
      { const int _e58 = seg_len;
      for (i = 1; i <= _e58; ++i) {
        frac_sea(i) = (1.0 - frac_land(i));
      } }
      for (int _i59 = 1; _i59 <= seg_len; ++_i59)
        frac_seaice(_i59) = 0.0;
      { const int _e60 = seg_len;
      for (i = 1; i <= _e60; ++i) {
        if ((frac_sea(i) > 0.0)) {
          { const int _e61 = ((first_sea_ice_tile + n_sea_ice_tile) - 1);
          for (j = first_sea_ice_tile; j <= _e61; ++j) {
            frac_seaice(i) = (frac_seaice(i) + (static_cast<double>(tile_fraction(((map_tile(1, i) + j) - 1))) / frac_sea(i)));
          } }
        }
      } }
      { const int _e62 = seg_len;
      for (i = 1; i <= _e62; ++i) {
        environ_flat_real(i, 1, m) = frac_seaice(i);
      } }
    }
    else if (_c51 == fldname_tstar) {
      for (int _i63 = 1; _i63 <= seg_len; ++_i63)
        meanval(_i63) = 0.0;
      { const int _e64 = seg_len;
      for (i = 1; i <= _e64; ++i) {
        { const int _e65 = n_surf_tile;
        for (j = 1; j <= _e65; ++j) {
          meanval(i) = (meanval(i) + ((static_cast<double>(tile_fraction(((map_tile(1, i) + j) - 1))) * static_cast<double>(tile_temperature(((map_tile(1, i) + j) - 1))))));
        } }
      } }
      { const int _e66 = seg_len;
      for (i = 1; i <= _e66; ++i) {
        environ_flat_real(i, 1, m) = meanval(i);
      } }
    }
    else if (_c51 == fldname_pstar) {
      { const int _e67 = seg_len;
      for (i = 1; i <= _e67; ++i) {
        environ_flat_real(i, 1, m) = (p_zero * frpow(static_cast<double>(exner_in_wth((map_wth(1, i) + 0))), ((1.0 / kappa))));
      } }
    }
    else if (_c51 == fldname_rough_length) {
      { const int _e68 = seg_len;
      for (i = 1; i <= _e68; ++i) {
        environ_flat_real(i, 1, m) = static_cast<double>(z0m(map_2d(1, i)));
      } }
    }
    else if (_c51 == fldname_ustar) {
      { const int _e69 = seg_len;
      for (i = 1; i <= _e69; ++i) {
        environ_flat_real(i, 1, m) = static_cast<double>(ustar(map_2d(1, i)));
      } }
    }
    else if (_c51 == fldname_surf_hf) {
      throw std::runtime_error("aerosol_ukca_code: lines 3369-3380 not ported (not run in the BOMEX reference)");
    }
    else if (_c51 == fldname_zbl) {
      { const int _e70 = seg_len;
      for (i = 1; i <= _e70; ++i) {
        environ_flat_real(i, 1, m) = static_cast<double>(zh(map_2d(1, i)));
      } }
    }
    else if (_c51 == fldname_u_scalar_10m) {
      throw std::runtime_error("aerosol_ukca_code: lines 3388-3390 not ported (not run in the BOMEX reference)");
    }
    else if (_c51 == fldname_chloro_sea) {
      throw std::runtime_error("aerosol_ukca_code: lines 3392-3394 not ported (not run in the BOMEX reference)");
    }
    else if (_c51 == fldname_dms_sea_conc) {
      throw std::runtime_error("aerosol_ukca_code: lines 3400-3403 not ported (not run in the BOMEX reference)");
    }
    else if (_c51 == fldname_dust_flux_div1) {
      { const int _e71 = seg_len;
      for (i = 1; i <= _e71; ++i) {
        environ_flat_real(i, 1, m) = static_cast<double>(dust_flux((map_dust(1, i) + 0)));
      } }
    }
    else if (_c51 == fldname_dust_flux_div2) {
      { const int _e72 = seg_len;
      for (i = 1; i <= _e72; ++i) {
        environ_flat_real(i, 1, m) = static_cast<double>(dust_flux((map_dust(1, i) + 1)));
      } }
    }
    else if (_c51 == fldname_dust_flux_div3) {
      { const int _e73 = seg_len;
      for (i = 1; i <= _e73; ++i) {
        environ_flat_real(i, 1, m) = static_cast<double>(dust_flux((map_dust(1, i) + 2)));
      } }
    }
    else if (_c51 == fldname_dust_flux_div4) {
      { const int _e74 = seg_len;
      for (i = 1; i <= _e74; ++i) {
        environ_flat_real(i, 1, m) = static_cast<double>(dust_flux((map_dust(1, i) + 3)));
      } }
    }
    else if (_c51 == fldname_dust_flux_div5) {
      { const int _e75 = seg_len;
      for (i = 1; i <= _e75; ++i) {
        environ_flat_real(i, 1, m) = static_cast<double>(dust_flux((map_dust(1, i) + 4)));
      } }
    }
    else if (_c51 == fldname_dust_flux_div6) {
      { const int _e76 = seg_len;
      for (i = 1; i <= _e76; ++i) {
        environ_flat_real(i, 1, m) = static_cast<double>(dust_flux((map_dust(1, i) + 5)));
      } }
    }
    else if (_c51 == fldname_zhsc) {
      { const int _e77 = seg_len;
      for (i = 1; i <= _e77; ++i) {
        environ_flat_real(i, 1, m) = static_cast<double>(zhsc(map_2d(1, i)));
      } }
    }
    else if (_c51 == fldname_surf_wetness) {
      throw std::runtime_error("aerosol_ukca_code: lines 3446-3485 not ported (not run in the BOMEX reference)");
    }
    else if (_c51 == fldname_cv_cloud_lwp) {
      { const int _e78 = seg_len;
      for (i = 1; i <= _e78; ++i) {
        environ_flat_real(i, 1, m) = static_cast<double>(conv_cloud_lwp(map_2d(1, i)));
      } }
    }
    else if (_c51 == fldname_surf_albedo) {
      { const int _e79 = seg_len;
      for (i = 1; i <= _e79; ++i) {
        environ_flat_real(i, 1, m) = static_cast<double>(surf_albedo(map_2d(1, i)));
      } }
    }
    else if (_c51 == fldname_grid_surf_area) {
      throw std::runtime_error("aerosol_ukca_code: lines 3499-3501 not ported (not run in the BOMEX reference)");
    }
    else {
    }
    }
  } }
  m_fields = env_names_flat_logical.size();
  environ_flat_logical = A3<lg>(1, seg_len, 1, 1, 1, m_fields);
  { const int _e80 = m_fields;
  for (m = 1; m <= _e80; ++m) {
    { const auto _c81 = env_names_flat_logical(m);
    if (_c81 == fldname_l_land) {
      { const int _e82 = seg_len;
      for (i = 1; i <= _e82; ++i) {
        environ_flat_logical(i, 1, m) = land_sea_mask(i, 1);
      } }
    }
    else {
    }
    }
  } }
  m_fields = env_names_flatpft_real.size();
  environ_flatpft_real = A4<double>(1, seg_len, 1, 1, 1, npft, 1, m_fields);
  { const int _e83 = m_fields;
  for (m = 1; m <= _e83; ++m) {
    { const auto _c84 = env_names_flatpft_real(m);
    if (_c84 == fldname_stcon) {
      throw std::runtime_error("aerosol_ukca_code: lines 3535-3542 not ported (not run in the BOMEX reference)");
    }
    else {
      throw std::runtime_error("aerosol_ukca_code: lines 3544-3546 not ported (not run in the BOMEX reference)");
    }
    }
  } }
  m_fields = env_names_fullht_real.size();
  environ_fullht_real = A4<double>(1, seg_len, 1, 1, 1, nlayers, 1, m_fields);
  { const int _e85 = m_fields;
  for (m = 1; m <= _e85; ++m) {
    { const auto _c86 = env_names_fullht_real(m);
    if (_c86 == fldname_o3_offline) {
      throw std::runtime_error("aerosol_ukca_code: lines 3559-3564 not ported (not run in the BOMEX reference)");
    }
    else if (_c86 == fldname_no3_offline) {
      throw std::runtime_error("aerosol_ukca_code: lines 3567-3572 not ported (not run in the BOMEX reference)");
    }
    else if (_c86 == fldname_oh_offline) {
      throw std::runtime_error("aerosol_ukca_code: lines 3575-3580 not ported (not run in the BOMEX reference)");
    }
    else if (_c86 == fldname_ho2_offline) {
      throw std::runtime_error("aerosol_ukca_code: lines 3583-3588 not ported (not run in the BOMEX reference)");
    }
    else if (_c86 == fldname_h2o2_limit) {
      throw std::runtime_error("aerosol_ukca_code: lines 3591-3596 not ported (not run in the BOMEX reference)");
    }
    else if (_c86 == fldname_theta) {
      { const int _e87 = seg_len;
      for (i = 1; i <= _e87; ++i) {
        { const int _e88 = nlayers;
        for (k = 1; k <= _e88; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(theta_wth((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (_c86 == fldname_exner_theta_lev) {
      { const int _e89 = seg_len;
      for (i = 1; i <= _e89; ++i) {
        { const int _e90 = nlayers;
        for (k = 1; k <= _e90; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(exner_in_wth((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (_c86 == fldname_p_theta_lev) {
      { const int _e91 = nlayers;
      for (k = 1; k <= _e91; ++k) {
        { const int _e92 = seg_len;
        for (i = 1; i <= _e92; ++i) {
          environ_fullht_real(i, 1, k, m) = p_theta_lev(i, 1, k);
        } }
      } }
    }
    else if (_c86 == fldname_p_rho_lev) {
      { const int _e93 = seg_len;
      for (i = 1; i <= _e93; ++i) {
        { const int _e94 = nlayers;
        for (k = 1; k <= _e94; ++k) {
          environ_fullht_real(i, 1, k, m) = (p_zero * frpow(static_cast<double>(exner_in_w3(((map_w3(1, i) + k) - 1))), ((1.0 / kappa))));
        } }
      } }
    }
    else if (_c86 == fldname_q) {
      { const int _e95 = seg_len;
      for (i = 1; i <= _e95; ++i) {
        { const int _e96 = nlayers;
        for (k = 1; k <= _e96; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(m_v_n((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (_c86 == fldname_qcl) {
      { const int _e97 = seg_len;
      for (i = 1; i <= _e97; ++i) {
        { const int _e98 = nlayers;
        for (k = 1; k <= _e98; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(m_cl_n((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (_c86 == fldname_qcf) {
      { const int _e99 = seg_len;
      for (i = 1; i <= _e99; ++i) {
        { const int _e100 = nlayers;
        for (k = 1; k <= _e100; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(m_cf_n((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (_c86 == fldname_bulk_cloud_frac) {
      { const int _e101 = seg_len;
      for (i = 1; i <= _e101; ++i) {
        { const int _e102 = nlayers;
        for (k = 1; k <= _e102; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(cf_bulk((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (_c86 == fldname_ls_rain3d) {
      { const int _e103 = seg_len;
      for (i = 1; i <= _e103; ++i) {
        { const int _e104 = nlayers;
        for (k = 1; k <= _e104; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(ls_rain_3d((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (_c86 == fldname_ls_snow3d) {
      { const int _e105 = seg_len;
      for (i = 1; i <= _e105; ++i) {
        { const int _e106 = nlayers;
        for (k = 1; k <= _e106; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(ls_snow_3d((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (_c86 == fldname_conv_rain3d) {
      { const int _e107 = seg_len;
      for (i = 1; i <= _e107; ++i) {
        { const int _e108 = nlayers;
        for (k = 1; k <= _e108; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(conv_rain_3d((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (_c86 == fldname_conv_snow3d) {
      { const int _e109 = seg_len;
      for (i = 1; i <= _e109; ++i) {
        { const int _e110 = nlayers;
        for (k = 1; k <= _e110; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(conv_snow_3d((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (_c86 == fldname_rho_r2) {
      { const int _e111 = seg_len;
      for (i = 1; i <= _e111; ++i) {
        { const int _e112 = nlayers;
        for (k = 1; k <= _e112; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(((wetrho_in_w3(((map_w3(1, i) + k) - 1))) * (fipow(r_rho_levels(i, 1, k), 2))));
        } }
      } }
    }
    else if (_c86 == fldname_rel_humid) {
      throw std::runtime_error("aerosol_ukca_code: lines 3704-3708 not ported (not run in the BOMEX reference)");
    }
    else if (_c86 == fldname_rel_humid_clear_sky) {
      { const int _e113 = nlayers;
      for (k = 1; k <= _e113; ++k) {
        { const int _e114 = seg_len;
        for (i = 1; i <= _e114; ++i) {
          environ_fullht_real(i, 1, k, m) = rel_humid_clear_sky(i, 1, k);
        } }
      } }
    }
    else if (_c86 == fldname_svp) {
      throw std::runtime_error("aerosol_ukca_code: lines 3718-3722 not ported (not run in the BOMEX reference)");
    }
    else if (_c86 == fldname_liq_cloud_frac) {
      { const int _e115 = seg_len;
      for (i = 1; i <= _e115; ++i) {
        { const int _e116 = nlayers;
        for (k = 1; k <= _e116; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(cf_liq((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (_c86 == fldname_autoconv) {
      { const int _e117 = seg_len;
      for (i = 1; i <= _e117; ++i) {
        { const int _e118 = nlayers;
        for (k = 1; k <= _e118; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(autoconv((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (_c86 == fldname_accretion) {
      { const int _e119 = seg_len;
      for (i = 1; i <= _e119; ++i) {
        { const int _e120 = nlayers;
        for (k = 1; k <= _e120; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(accretion((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (_c86 == fldname_rim_cry) {
      { const int _e121 = seg_len;
      for (i = 1; i <= _e121; ++i) {
        { const int _e122 = nlayers;
        for (k = 1; k <= _e122; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(rim_cry((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (_c86 == fldname_rim_agg) {
      { const int _e123 = seg_len;
      for (i = 1; i <= _e123; ++i) {
        { const int _e124 = nlayers;
        for (k = 1; k <= _e124; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(rim_agg((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (_c86 == fldname_vertvel) {
      throw std::runtime_error("aerosol_ukca_code: lines 3765-3770 not ported (not run in the BOMEX reference)");
    }
    else if (_c86 == fldname_area_cloud_frac) {
      { const int _e125 = seg_len;
      for (i = 1; i <= _e125; ++i) {
        { const int _e126 = nlayers;
        for (k = 1; k <= _e126; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(area_cloud_frac((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (_c86 == fldname_conv_cloud_amount) {
      { const int _e127 = seg_len;
      for (i = 1; i <= _e127; ++i) {
        { const int _e128 = nlayers;
        for (k = 1; k <= _e128; ++k) {
          environ_fullht_real(i, 1, k, m) = static_cast<double>(conv_cloud_amount((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (_c86 == fldname_grid_volume) {
      throw std::runtime_error("aerosol_ukca_code: lines 3789-3793 not ported (not run in the BOMEX reference)");
    }
    else if (_c86 == fldname_grid_airmass) {
      throw std::runtime_error("aerosol_ukca_code: lines 3797-3802 not ported (not run in the BOMEX reference)");
    }
    else {
    }
    }
  } }
  m_fields = env_names_fullht0_real.size();
  environ_fullht0_real = A4<double>(1, seg_len, 1, 1, 0, nlayers, 1, m_fields);
  { const int _e129 = m_fields;
  for (m = 1; m <= _e129; ++m) {
    { const auto _c130 = env_names_fullht0_real(m);
    if (_c130 == fldname_interf_z) {
      throw std::runtime_error("aerosol_ukca_code: lines 3818-3832 not ported (not run in the BOMEX reference)");
    }
    else {
      throw std::runtime_error("aerosol_ukca_code: lines 3835-3837 not ported (not run in the BOMEX reference)");
    }
    }
  } }
  m_fields = env_names_fullhtp1_real.size();
  nlayers_plus_one = (nlayers + 1);
  environ_fullhtp1_real = A4<double>(1, seg_len, 1, 1, 1, nlayers_plus_one, 1, m_fields);
  { const int _e131 = m_fields;
  for (m = 1; m <= _e131; ++m) {
    { const auto _c132 = env_names_fullhtp1_real(m);
    if (_c132 == fldname_exner_rho_lev) {
      { const int _e133 = seg_len;
      for (i = 1; i <= _e133; ++i) {
        { const int _e134 = nlayers;
        for (k = 1; k <= _e134; ++k) {
          environ_fullhtp1_real(i, 1, k, m) = static_cast<double>(exner_in_w3(((map_w3(1, i) + k) - 1)));
        } }
      } }
      { const int _e135 = seg_len;
      for (i = 1; i <= _e135; ++i) {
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
  { const int _e136 = m_fields;
  for (m = 1; m <= _e136; ++m) {
    { const auto _c137 = env_names_bllev_real(m);
    if (_c137 == fldname_rhokh_rdz) {
      { const int _e138 = seg_len;
      for (i = 1; i <= _e138; ++i) {
        { const int _e139 = bl_levels;
        for (k = 2; k <= _e139; ++k) {
          environ_bllev_real(i, 1, k, m) = static_cast<double>((rhokh_bl(((map_w3(1, i) + k) - 1)) * rdz_tq_bl(((map_w3(1, i) + k) - 1))));
        } }
      } }
    }
    else if (_c137 == fldname_dtrdz) {
      { const int _e140 = seg_len;
      for (i = 1; i <= _e140; ++i) {
        { const int _e141 = bl_levels;
        for (k = 1; k <= _e141; ++k) {
          environ_bllev_real(i, 1, k, m) = static_cast<double>(dtrdz_tq_bl((map_wth(1, i) + k)));
        } }
      } }
    }
    else if (_c137 == fldname_bl_tke) {
      throw std::runtime_error("aerosol_ukca_code: lines 3911-3916 not ported (not run in the BOMEX reference)");
    }
    else {
    }
    }
  } }
  m_fields = env_names_entlev_real.size();
  environ_entlev_real = A4<double>(1, seg_len, 1, 1, 1, nlev_ent_tr_mix, 1, m_fields);
  { const int _e142 = m_fields;
  for (m = 1; m <= _e142; ++m) {
    { const auto _c143 = env_names_entlev_real(m);
    if (_c143 == fldname_we_lim) {
      { const int _e144 = seg_len;
      for (i = 1; i <= _e144; ++i) {
        { const int _e145 = nlev_ent_tr_mix;
        for (k = 1; k <= _e145; ++k) {
          environ_entlev_real(i, 1, k, m) = static_cast<double>(ent_we_lim(((map_ent(1, i) + k) - 1)));
        } }
      } }
    }
    else if (_c143 == fldname_t_frac) {
      { const int _e146 = seg_len;
      for (i = 1; i <= _e146; ++i) {
        { const int _e147 = nlev_ent_tr_mix;
        for (k = 1; k <= _e147; ++k) {
          environ_entlev_real(i, 1, k, m) = static_cast<double>(ent_t_frac(((map_ent(1, i) + k) - 1)));
        } }
      } }
    }
    else if (_c143 == fldname_zrzi) {
      { const int _e148 = seg_len;
      for (i = 1; i <= _e148; ++i) {
        { const int _e149 = nlev_ent_tr_mix;
        for (k = 1; k <= _e149; ++k) {
          environ_entlev_real(i, 1, k, m) = static_cast<double>(ent_zrzi(((map_ent(1, i) + k) - 1)));
        } }
      } }
    }
    else if (_c143 == fldname_we_lim_dsc) {
      { const int _e150 = seg_len;
      for (i = 1; i <= _e150; ++i) {
        { const int _e151 = nlev_ent_tr_mix;
        for (k = 1; k <= _e151; ++k) {
          environ_entlev_real(i, 1, k, m) = static_cast<double>(ent_we_lim_dsc(((map_ent(1, i) + k) - 1)));
        } }
      } }
    }
    else if (_c143 == fldname_t_frac_dsc) {
      { const int _e152 = seg_len;
      for (i = 1; i <= _e152; ++i) {
        { const int _e153 = nlev_ent_tr_mix;
        for (k = 1; k <= _e153; ++k) {
          environ_entlev_real(i, 1, k, m) = static_cast<double>(ent_t_frac_dsc(((map_ent(1, i) + k) - 1)));
        } }
      } }
    }
    else if (_c143 == fldname_zrzi_dsc) {
      { const int _e154 = seg_len;
      for (i = 1; i <= _e154; ++i) {
        { const int _e155 = nlev_ent_tr_mix;
        for (k = 1; k <= _e155; ++k) {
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
    { const int _e156 = m_fields;
    for (m = 1; m <= _e156; ++m) {
      { const auto _c157 = env_names_land_real(m);
      if (_c157 == fldname_frac_land) {
        throw std::runtime_error("aerosol_ukca_code: lines 4005-4007 not ported (not run in the BOMEX reference)");
      }
      else if (_c157 == fldname_soil_moisture_layer1) {
        throw std::runtime_error("aerosol_ukca_code: lines 4010-4013 not ported (not run in the BOMEX reference)");
      }
      else {
        throw std::runtime_error("aerosol_ukca_code: lines 4015-4017 not ported (not run in the BOMEX reference)");
      }
      }
    } }
  }
  m_fields = env_names_landtile_real.size();
  environ_landtile_real = A3<double>(1, n_land_pts, 1, n_land_tile, 1, m_fields);
  if (l_land_any) {
    { const int _e158 = m_fields;
    for (m = 1; m <= _e158; ++m) {
      { const auto _c159 = env_names_landtile_real(m);
      if (_c159 == fldname_frac_surft) {
        throw std::runtime_error("aerosol_ukca_code: lines 4031-4035 not ported (not run in the BOMEX reference)");
      }
      else if (_c159 == fldname_tstar_surft) {
        throw std::runtime_error("aerosol_ukca_code: lines 4037-4044 not ported (not run in the BOMEX reference)");
      }
      else if (_c159 == fldname_z0_surft) {
        throw std::runtime_error("aerosol_ukca_code: lines 4046-4050 not ported (not run in the BOMEX reference)");
      }
      else {
        throw std::runtime_error("aerosol_ukca_code: lines 4052-4055 not ported (not run in the BOMEX reference)");
      }
      }
    } }
  }
  m_fields = env_names_landtile_logical.size();
  environ_landtile_logical = A3<lg>(1, n_land_pts, 1, n_land_tile, 1, m_fields);
  if (l_land_any) {
    { const int _e160 = m_fields;
    for (m = 1; m <= _e160; ++m) {
      { const auto _c161 = env_names_landtile_logical(m);
      if (_c161 == fldname_l_active_surft) {
        throw std::runtime_error("aerosol_ukca_code: lines 4071-4094 not ported (not run in the BOMEX reference)");
      }
      else {
        throw std::runtime_error("aerosol_ukca_code: lines 4097-4100 not ported (not run in the BOMEX reference)");
      }
      }
    } }
  }
  ancil_info_nullify(ainfo);
  ancil_info_dealloc(ainfo_data);
  m_fields = env_names_landpft_real.size();
  environ_landpft_real = A3<double>(1, n_land_pts, 1, npft, 1, m_fields);
  if (l_land_any) {
    { const int _e162 = m_fields;
    for (m = 1; m <= _e162; ++m) {
      { const auto _c163 = env_names_landpft_real(m);
      if (_c163 == fldname_lai_pft) {
        throw std::runtime_error("aerosol_ukca_code: lines 4118-4122 not ported (not run in the BOMEX reference)");
      }
      else if (_c163 == fldname_canht_pft) {
        throw std::runtime_error("aerosol_ukca_code: lines 4125-4129 not ported (not run in the BOMEX reference)");
      }
      else {
        throw std::runtime_error("aerosol_ukca_code: lines 4131-4133 not ported (not run in the BOMEX reference)");
      }
      }
    } }
  }
  m_fields = emiss_names_flat.size();
  emissions_flat = A3<double>(1, seg_len, 1, 1, 1, m_fields);
  { const int _e164 = emiss_names_flat.size();
  for (m = 1; m <= _e164; ++m) {
    { const auto _c165 = emiss_names_flat(m);
    if (_c165 == "emissions_C2H6") {
      throw std::runtime_error("aerosol_ukca_code: lines 4146-4148 not ported (not run in the BOMEX reference)");
    }
    else if (_c165 == "emissions_C3H8") {
      throw std::runtime_error("aerosol_ukca_code: lines 4150-4152 not ported (not run in the BOMEX reference)");
    }
    else if (_c165 == "emissions_C5H8") {
      throw std::runtime_error("aerosol_ukca_code: lines 4154-4156 not ported (not run in the BOMEX reference)");
    }
    else if (_c165 == "emissions_CH4") {
      throw std::runtime_error("aerosol_ukca_code: lines 4158-4160 not ported (not run in the BOMEX reference)");
    }
    else if (_c165 == "emissions_CO") {
      throw std::runtime_error("aerosol_ukca_code: lines 4162-4164 not ported (not run in the BOMEX reference)");
    }
    else if (_c165 == "emissions_HCHO") {
      throw std::runtime_error("aerosol_ukca_code: lines 4166-4168 not ported (not run in the BOMEX reference)");
    }
    else if (_c165 == "emissions_Me2CO") {
      throw std::runtime_error("aerosol_ukca_code: lines 4170-4172 not ported (not run in the BOMEX reference)");
    }
    else if (_c165 == "emissions_MeCHO") {
      throw std::runtime_error("aerosol_ukca_code: lines 4174-4176 not ported (not run in the BOMEX reference)");
    }
    else if (_c165 == "emissions_MeOH") {
      throw std::runtime_error("aerosol_ukca_code: lines 4178-4180 not ported (not run in the BOMEX reference)");
    }
    else if (_c165 == "emissions_NH3") {
      throw std::runtime_error("aerosol_ukca_code: lines 4182-4184 not ported (not run in the BOMEX reference)");
    }
    else if (_c165 == "emissions_NO") {
      throw std::runtime_error("aerosol_ukca_code: lines 4186-4188 not ported (not run in the BOMEX reference)");
    }
    else if (_c165 == "emissions_BC_biofuel") {
      throw std::runtime_error("aerosol_ukca_code: lines 4190-4192 not ported (not run in the BOMEX reference)");
    }
    else if (_c165 == "emissions_BC_fossil") {
      throw std::runtime_error("aerosol_ukca_code: lines 4194-4196 not ported (not run in the BOMEX reference)");
    }
    else if (_c165 == "emissions_BC_biomass_high") {
      throw std::runtime_error("aerosol_ukca_code: lines 4198-4200 not ported (not run in the BOMEX reference)");
    }
    else if (_c165 == "emissions_BC_biomass_low") {
      throw std::runtime_error("aerosol_ukca_code: lines 4202-4204 not ported (not run in the BOMEX reference)");
    }
    else if (_c165 == "emissions_DMS") {
      throw std::runtime_error("aerosol_ukca_code: lines 4206-4208 not ported (not run in the BOMEX reference)");
    }
    else if (_c165 == "emissions_Monoterp") {
      throw std::runtime_error("aerosol_ukca_code: lines 4210-4212 not ported (not run in the BOMEX reference)");
    }
    else if (_c165 == "emissions_OM_biofuel") {
      throw std::runtime_error("aerosol_ukca_code: lines 4214-4216 not ported (not run in the BOMEX reference)");
    }
    else if (_c165 == "emissions_OM_biomass_high") {
      throw std::runtime_error("aerosol_ukca_code: lines 4218-4220 not ported (not run in the BOMEX reference)");
    }
    else if (_c165 == "emissions_OM_biomass_low") {
      throw std::runtime_error("aerosol_ukca_code: lines 4222-4224 not ported (not run in the BOMEX reference)");
    }
    else if (_c165 == "emissions_OM_fossil") {
      throw std::runtime_error("aerosol_ukca_code: lines 4226-4228 not ported (not run in the BOMEX reference)");
    }
    else if (_c165 == "emissions_SO2_high") {
      throw std::runtime_error("aerosol_ukca_code: lines 4230-4232 not ported (not run in the BOMEX reference)");
    }
    else if (_c165 == "emissions_SO2_low") {
      throw std::runtime_error("aerosol_ukca_code: lines 4234-4236 not ported (not run in the BOMEX reference)");
    }
    else {
      throw std::runtime_error("aerosol_ukca_code: lines 4238-4240 not ported (not run in the BOMEX reference)");
    }
    }
  } }
  m_fields = emiss_names_fullht.size();
  emissions_fullht = A4<double>(1, seg_len, 1, 1, 1, nlayers, 1, m_fields);
  { const int _e166 = emiss_names_fullht.size();
  for (m = 1; m <= _e166; ++m) {
    { const auto _c167 = emiss_names_fullht(m);
    if (_c167 == "emissions_NO_aircrft") {
      throw std::runtime_error("aerosol_ukca_code: lines 4252-4257 not ported (not run in the BOMEX reference)");
    }
    else if (_c167 == "emissions_BC_biomass") {
      throw std::runtime_error("aerosol_ukca_code: lines 4259-4264 not ported (not run in the BOMEX reference)");
    }
    else if (_c167 == "emissions_OM_biomass") {
      throw std::runtime_error("aerosol_ukca_code: lines 4266-4271 not ported (not run in the BOMEX reference)");
    }
    else if (_c167 == "emissions_SO2_nat") {
      throw std::runtime_error("aerosol_ukca_code: lines 4273-4278 not ported (not run in the BOMEX reference)");
    }
    else {
      throw std::runtime_error("aerosol_ukca_code: lines 4280-4282 not ported (not run in the BOMEX reference)");
    }
    }
  } }
  if ((chem_scheme == chem_scheme_strattrop)) {
    throw std::runtime_error("aerosol_ukca_code: lines 4289-4309 not ported (not run in the BOMEX reference)");
  } else {
    environ_fullhtphot_real = A5<double>(1, 1, 1, 1, 1, 1, 1, 1, 1, 0);
  }
  diag_fullht_real = A4<double>(1, seg_len, 1, 1, 1, nlayers, 1, n_req_ukca_diags_3d);
  for (int _i168 = 1; _i168 <= n_req_ukca_diags_3d; ++_i168)
    idiag_status_3d(_i168) = ukca_diag_status_inactive;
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
  { const int _e169 = tracer_names.size();
  for (m = 1; m <= _e169; ++m) {
    { const auto _c170 = tracer_names(m);
    if (_c170 == fldname_o3p) {
      throw std::runtime_error("aerosol_ukca_code: lines 4431-4438 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_o3) {
      throw std::runtime_error("aerosol_ukca_code: lines 4440-4447 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_n) {
      throw std::runtime_error("aerosol_ukca_code: lines 4449-4456 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_no) {
      throw std::runtime_error("aerosol_ukca_code: lines 4458-4465 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_no3) {
      throw std::runtime_error("aerosol_ukca_code: lines 4467-4474 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_lumped_n) {
      throw std::runtime_error("aerosol_ukca_code: lines 4476-4483 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_n2o5) {
      throw std::runtime_error("aerosol_ukca_code: lines 4485-4492 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_ho2no2) {
      throw std::runtime_error("aerosol_ukca_code: lines 4494-4501 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_hono2) {
      throw std::runtime_error("aerosol_ukca_code: lines 4503-4510 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_h2o2) {
      throw std::runtime_error("aerosol_ukca_code: lines 4512-4519 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_ch4) {
      throw std::runtime_error("aerosol_ukca_code: lines 4521-4528 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_co) {
      throw std::runtime_error("aerosol_ukca_code: lines 4530-4537 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_hcho) {
      throw std::runtime_error("aerosol_ukca_code: lines 4539-4546 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_meoo) {
      throw std::runtime_error("aerosol_ukca_code: lines 4548-4555 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_meooh) {
      throw std::runtime_error("aerosol_ukca_code: lines 4557-4564 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_h) {
      throw std::runtime_error("aerosol_ukca_code: lines 4566-4573 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_ch2o) {
    }
    else if (_c170 == fldname_oh) {
      throw std::runtime_error("aerosol_ukca_code: lines 4577-4584 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_ho2) {
      throw std::runtime_error("aerosol_ukca_code: lines 4586-4593 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_cl) {
      throw std::runtime_error("aerosol_ukca_code: lines 4595-4602 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_cl2o2) {
      throw std::runtime_error("aerosol_ukca_code: lines 4604-4611 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_clo) {
      throw std::runtime_error("aerosol_ukca_code: lines 4613-4620 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_oclo) {
      throw std::runtime_error("aerosol_ukca_code: lines 4622-4629 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_br) {
      throw std::runtime_error("aerosol_ukca_code: lines 4631-4638 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_lumped_br) {
      throw std::runtime_error("aerosol_ukca_code: lines 4640-4647 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_brcl) {
      throw std::runtime_error("aerosol_ukca_code: lines 4649-4656 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_brono2) {
      throw std::runtime_error("aerosol_ukca_code: lines 4658-4665 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_n2o) {
      throw std::runtime_error("aerosol_ukca_code: lines 4667-4674 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_lumped_cl) {
      throw std::runtime_error("aerosol_ukca_code: lines 4676-4683 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_hocl) {
      throw std::runtime_error("aerosol_ukca_code: lines 4685-4692 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_hbr) {
      throw std::runtime_error("aerosol_ukca_code: lines 4694-4701 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_hobr) {
      throw std::runtime_error("aerosol_ukca_code: lines 4703-4710 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_clono2) {
      throw std::runtime_error("aerosol_ukca_code: lines 4712-4719 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_cfcl3) {
      throw std::runtime_error("aerosol_ukca_code: lines 4721-4728 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_cf2cl2) {
      throw std::runtime_error("aerosol_ukca_code: lines 4730-4737 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_mebr) {
      throw std::runtime_error("aerosol_ukca_code: lines 4739-4746 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_hono) {
      throw std::runtime_error("aerosol_ukca_code: lines 4748-4755 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_c2h6) {
      throw std::runtime_error("aerosol_ukca_code: lines 4757-4764 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_etoo) {
      throw std::runtime_error("aerosol_ukca_code: lines 4766-4773 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_etooh) {
      throw std::runtime_error("aerosol_ukca_code: lines 4775-4782 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_mecho) {
      throw std::runtime_error("aerosol_ukca_code: lines 4784-4791 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_meco3) {
      throw std::runtime_error("aerosol_ukca_code: lines 4793-4800 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_pan) {
      throw std::runtime_error("aerosol_ukca_code: lines 4802-4809 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_c3h8) {
      throw std::runtime_error("aerosol_ukca_code: lines 4811-4818 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_n_proo) {
      throw std::runtime_error("aerosol_ukca_code: lines 4820-4827 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_i_proo) {
      throw std::runtime_error("aerosol_ukca_code: lines 4829-4836 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_n_prooh) {
      throw std::runtime_error("aerosol_ukca_code: lines 4838-4845 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_i_prooh) {
      throw std::runtime_error("aerosol_ukca_code: lines 4847-4854 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_etcho) {
      throw std::runtime_error("aerosol_ukca_code: lines 4856-4863 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_etco3) {
      throw std::runtime_error("aerosol_ukca_code: lines 4865-4872 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_me2co) {
      throw std::runtime_error("aerosol_ukca_code: lines 4874-4881 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_mecoch2oo) {
      throw std::runtime_error("aerosol_ukca_code: lines 4883-4890 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_mecoch2ooh) {
      throw std::runtime_error("aerosol_ukca_code: lines 4892-4899 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_ppan) {
      throw std::runtime_error("aerosol_ukca_code: lines 4901-4908 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_meono2) {
      throw std::runtime_error("aerosol_ukca_code: lines 4910-4917 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_c5h8) {
      throw std::runtime_error("aerosol_ukca_code: lines 4919-4926 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_iso2) {
      throw std::runtime_error("aerosol_ukca_code: lines 4928-4935 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_isooh) {
      throw std::runtime_error("aerosol_ukca_code: lines 4937-4944 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_ison) {
      throw std::runtime_error("aerosol_ukca_code: lines 4946-4953 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_macr) {
      throw std::runtime_error("aerosol_ukca_code: lines 4955-4962 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_macrooh) {
      throw std::runtime_error("aerosol_ukca_code: lines 4964-4971 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_macro2) {
      throw std::runtime_error("aerosol_ukca_code: lines 4973-4980 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_mpan) {
      throw std::runtime_error("aerosol_ukca_code: lines 4982-4989 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_hacet) {
      throw std::runtime_error("aerosol_ukca_code: lines 4991-4998 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_mgly) {
      throw std::runtime_error("aerosol_ukca_code: lines 5000-5007 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_nald) {
      throw std::runtime_error("aerosol_ukca_code: lines 5009-5016 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_hcooh) {
      throw std::runtime_error("aerosol_ukca_code: lines 5018-5025 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_meco3h) {
      throw std::runtime_error("aerosol_ukca_code: lines 5027-5034 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_meco2h) {
      throw std::runtime_error("aerosol_ukca_code: lines 5036-5043 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_h2) {
      throw std::runtime_error("aerosol_ukca_code: lines 5045-5052 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_meoh) {
      throw std::runtime_error("aerosol_ukca_code: lines 5054-5061 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_msa) {
      throw std::runtime_error("aerosol_ukca_code: lines 5063-5070 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_nh3) {
      throw std::runtime_error("aerosol_ukca_code: lines 5072-5079 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_cs2) {
      throw std::runtime_error("aerosol_ukca_code: lines 5081-5088 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_csul) {
      throw std::runtime_error("aerosol_ukca_code: lines 5090-5097 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_h2s) {
      throw std::runtime_error("aerosol_ukca_code: lines 5099-5106 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_so3) {
      throw std::runtime_error("aerosol_ukca_code: lines 5108-5115 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_passive_o3) {
      throw std::runtime_error("aerosol_ukca_code: lines 5117-5124 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_age_of_air) {
      throw std::runtime_error("aerosol_ukca_code: lines 5126-5133 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_dms) {
      throw std::runtime_error("aerosol_ukca_code: lines 5135-5142 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_so2) {
      throw std::runtime_error("aerosol_ukca_code: lines 5144-5151 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_h2so4) {
      throw std::runtime_error("aerosol_ukca_code: lines 5153-5160 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_dmso) {
      throw std::runtime_error("aerosol_ukca_code: lines 5162-5169 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_monoterpene) {
      throw std::runtime_error("aerosol_ukca_code: lines 5171-5178 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_secondary_organic) {
      throw std::runtime_error("aerosol_ukca_code: lines 5180-5188 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_n_nuc_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 5190-5197 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_nuc_sol_su) {
      throw std::runtime_error("aerosol_ukca_code: lines 5199-5206 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_nuc_sol_om) {
      throw std::runtime_error("aerosol_ukca_code: lines 5208-5215 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_n_ait_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 5217-5224 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_ait_sol_su) {
      throw std::runtime_error("aerosol_ukca_code: lines 5226-5233 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_ait_sol_bc) {
      throw std::runtime_error("aerosol_ukca_code: lines 5235-5242 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_ait_sol_om) {
      throw std::runtime_error("aerosol_ukca_code: lines 5244-5251 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_n_acc_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 5253-5260 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_acc_sol_su) {
      throw std::runtime_error("aerosol_ukca_code: lines 5262-5269 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_acc_sol_bc) {
      throw std::runtime_error("aerosol_ukca_code: lines 5271-5278 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_acc_sol_om) {
      throw std::runtime_error("aerosol_ukca_code: lines 5280-5287 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_acc_sol_ss) {
      throw std::runtime_error("aerosol_ukca_code: lines 5289-5296 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_acc_sol_du) {
    }
    else if (_c170 == fldname_n_cor_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 5300-5307 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_cor_sol_su) {
      throw std::runtime_error("aerosol_ukca_code: lines 5309-5316 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_cor_sol_bc) {
      throw std::runtime_error("aerosol_ukca_code: lines 5318-5325 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_cor_sol_om) {
      throw std::runtime_error("aerosol_ukca_code: lines 5327-5334 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_cor_sol_ss) {
      throw std::runtime_error("aerosol_ukca_code: lines 5336-5343 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_cor_sol_du) {
    }
    else if (_c170 == fldname_n_ait_ins) {
      throw std::runtime_error("aerosol_ukca_code: lines 5347-5354 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_ait_ins_bc) {
      throw std::runtime_error("aerosol_ukca_code: lines 5356-5363 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_ait_ins_om) {
      throw std::runtime_error("aerosol_ukca_code: lines 5365-5372 not ported (not run in the BOMEX reference)");
    }
    else if (_c170 == fldname_n_acc_ins) {
      { const int _e171 = seg_len;
      for (i = 1; i <= _e171; ++i) {
        { const int _e172 = nlayers;
        for (k = 1; k <= _e172; ++k) {
          n_acc_ins((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        n_acc_ins((map_wth(1, i) + 0)) = n_acc_ins((map_wth(1, i) + 1));
      } }
    }
    else if (_c170 == fldname_acc_ins_du) {
      { const int _e173 = seg_len;
      for (i = 1; i <= _e173; ++i) {
        { const int _e174 = nlayers;
        for (k = 1; k <= _e174; ++k) {
          acc_ins_du((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        acc_ins_du((map_wth(1, i) + 0)) = acc_ins_du((map_wth(1, i) + 1));
      } }
    }
    else if (_c170 == fldname_n_cor_ins) {
      { const int _e175 = seg_len;
      for (i = 1; i <= _e175; ++i) {
        { const int _e176 = nlayers;
        for (k = 1; k <= _e176; ++k) {
          n_cor_ins((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        n_cor_ins((map_wth(1, i) + 0)) = n_cor_ins((map_wth(1, i) + 1));
      } }
    }
    else if (_c170 == fldname_cor_ins_du) {
      { const int _e177 = seg_len;
      for (i = 1; i <= _e177; ++i) {
        { const int _e178 = nlayers;
        for (k = 1; k <= _e178; ++k) {
          cor_ins_du((map_wth(1, i) + k)) = static_cast<double>(tracer(i, 1, k, m));
        } }
        cor_ins_du((map_wth(1, i) + 0)) = cor_ins_du((map_wth(1, i) + 1));
      } }
    }
    }
  } }
  { const int _e179 = ntp_names.size();
  for (m = 1; m <= _e179; ++m) {
    { const auto _c180 = ntp_names(m);
    if (_c180 == fldname_cloud_drop_no_conc) {
      throw std::runtime_error("aerosol_ukca_code: lines 5418-5426 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_surfarea) {
    }
    else if (_c180 == fldname_drydp_ait_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 5430-5436 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_drydp_acc_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 5438-5444 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_drydp_cor_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 5446-5452 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_drydp_ait_ins) {
      throw std::runtime_error("aerosol_ukca_code: lines 5454-5460 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_drydp_acc_ins) {
      throw std::runtime_error("aerosol_ukca_code: lines 5462-5468 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_drydp_cor_ins) {
      throw std::runtime_error("aerosol_ukca_code: lines 5470-5476 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_wetdp_ait_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 5478-5484 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_wetdp_acc_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 5486-5492 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_wetdp_cor_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 5494-5500 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_rhopar_ait_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 5502-5508 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_rhopar_acc_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 5510-5516 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_rhopar_cor_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 5518-5524 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_rhopar_ait_ins) {
      throw std::runtime_error("aerosol_ukca_code: lines 5526-5532 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_rhopar_acc_ins) {
      throw std::runtime_error("aerosol_ukca_code: lines 5534-5540 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_rhopar_cor_ins) {
      throw std::runtime_error("aerosol_ukca_code: lines 5542-5548 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_pvol_su_ait_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 5550-5557 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_pvol_bc_ait_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 5559-5566 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_pvol_om_ait_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 5568-5575 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_pvol_wat_ait_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 5577-5585 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_pvol_su_acc_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 5587-5595 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_pvol_bc_acc_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 5597-5605 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_pvol_om_acc_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 5607-5615 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_pvol_ss_acc_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 5617-5625 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_pvol_du_acc_sol) {
    }
    else if (_c180 == fldname_pvol_wat_acc_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 5629-5637 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_pvol_su_cor_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 5639-5646 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_pvol_bc_cor_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 5648-5655 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_pvol_om_cor_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 5657-5664 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_pvol_ss_cor_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 5666-5673 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_pvol_du_cor_sol) {
    }
    else if (_c180 == fldname_pvol_wat_cor_sol) {
      throw std::runtime_error("aerosol_ukca_code: lines 5677-5685 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_pvol_bc_ait_ins) {
      throw std::runtime_error("aerosol_ukca_code: lines 5687-5694 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_pvol_om_ait_ins) {
      throw std::runtime_error("aerosol_ukca_code: lines 5696-5703 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_pvol_du_acc_ins) {
      throw std::runtime_error("aerosol_ukca_code: lines 5705-5712 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_pvol_du_cor_ins) {
      throw std::runtime_error("aerosol_ukca_code: lines 5714-5721 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_no2) {
      throw std::runtime_error("aerosol_ukca_code: lines 5723-5729 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_bro) {
      throw std::runtime_error("aerosol_ukca_code: lines 5731-5737 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_hcl) {
      throw std::runtime_error("aerosol_ukca_code: lines 5739-5745 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_o1d) {
      throw std::runtime_error("aerosol_ukca_code: lines 5747-5753 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_meoo) {
      throw std::runtime_error("aerosol_ukca_code: lines 5756-5762 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_etoo) {
      throw std::runtime_error("aerosol_ukca_code: lines 5764-5770 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_meco3) {
      throw std::runtime_error("aerosol_ukca_code: lines 5772-5778 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_n_proo) {
      throw std::runtime_error("aerosol_ukca_code: lines 5780-5786 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_i_proo) {
      throw std::runtime_error("aerosol_ukca_code: lines 5788-5794 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_etco3) {
      throw std::runtime_error("aerosol_ukca_code: lines 5796-5802 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_mecoch2oo) {
      throw std::runtime_error("aerosol_ukca_code: lines 5804-5810 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_macro2) {
      throw std::runtime_error("aerosol_ukca_code: lines 5812-5818 not ported (not run in the BOMEX reference)");
    }
    else if (_c180 == fldname_iso2) {
      { const int _e181 = seg_len;
      for (i = 1; i <= _e181; ++i) {
        throw std::runtime_error("aerosol_ukca_code: lines 5821-5825 not ported (not run in the BOMEX reference)");
      } }
    }
    }
  } }
  ntp = decltype(ntp)();
  tracer = decltype(tracer)();
  { const int _e182 = n_req_ukca_diags_3d;
  for (m = 1; m <= _e182; ++m) {
    if ((idiag_status_3d(m) == ukca_diag_status_inactive)) continue;
    { const int _e183 = seg_len;
    for (i = 1; i <= _e183; ++i) {
      throw std::runtime_error("aerosol_ukca_code: lines 5838-5841 not ported (not run in the BOMEX reference)");
    } }
  } }
  diag_fullht_real = decltype(diag_fullht_real)();
}

}  // namespace lfric::physics::uk
