// conv_comorph_kernel_mod (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/conv_comorph_kernel_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/aerosol_config_mod.hpp"
#include "science/physics_schemes/um/modules/bl_option_mod.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/cv_run_mod.hpp"
#include "science/physics_schemes/um/modules/jules_surface_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/timestep_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/calc_conv_incs_mod.hpp"
#include "science/physics_schemes/um/modules/umprintmgr.hpp"
#include "science/physics_schemes/comorph/modules/constants_mod.hpp"
#include "science/physics_schemes/um/modules/timestepping_config_mod.hpp"
#include "science/physics_schemes/um/modules/microphysics_config_mod.hpp"
#include "science/physics_schemes/comorph/gen/set_constants_from_um.hpp"
#include "science/physics_schemes/comorph/gen/calc_conv_incs.hpp"
#include "science/physics_schemes/comorph/gen/fracs_consistency.hpp"
#include "science/physics_schemes/comorph/gen/conv_update_precfrac.hpp"
#include "science/physics_schemes/comorph/gen/interp_turb.hpp"
#include "science/physics_schemes/comorph/gen/calc_turb_len.hpp"
#include "science/physics_schemes/comorph/gen/limit_turb_perts.hpp"
#include "science/physics_schemes/comorph/gen/raise_error.hpp"
#include "science/physics_schemes/comorph/gen/assign_fields.hpp"
#include "science/physics_schemes/comorph/gen/comorph_ctl.hpp"
#include "science/physics_schemes/comorph/gen/grid_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/turb_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/cloudfracs_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/fields_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/comorph_conv_cloud_extras.hpp"

namespace lfric::physics::cm {

// conv_comorph_code (conv_comorph_kernel_mod.f90 lines 465-3518)
void conv_comorph_code(int nlayers, int seg_len, int outer, double* rho_in_w3_p, double* rho_in_wth_p, double* wetrho_in_w3_p, double* wetrho_in_wth_p, double* exner_in_w3_p, double* exner_in_wth_p, double* delta_p, double* theta_n_p, double* u_in_w3_p, double* v_in_w3_p, double* w_in_wth_p, double* theta_latest_p, double* u_in_w3_latest_p, double* v_in_w3_latest_p, double* height_w3_p, double* height_wth_p, double* dt_conv_p, double* dmv_conv_p, double* dmcl_conv_p, double* dms_conv_p, double* du_conv_p, double* dv_conv_p, double* conv_prog_dtheta_p, double* conv_prog_dmv_p, double* mv_n_p, double* mcl_n_p, double* mci_n_p, double* mr_n_p, double* mg_n_p, double* ms_n_p, double* m_v_p, double* m_cl_p, double* m_ci_p, double* m_r_p, double* m_g_p, double* m_s_p, double* cf_ice_p, double* cf_liq_p, double* cf_bulk_p, double* cca_p, double* ccw_p, double* precfrac_p, double* cf_liq_n_p, double* cf_fro_n_p, double* cf_bulk_n_p, double* cape_diluted_p, double* cca_2d_p, double* dd_mf_cb_p, double* massflux_up_p, double* massflux_down_p, double* tke_bl_p, double* pressure_inc_env_p, double* zh_2d_p, double* zh_nonloc_p, double* inv_depth_p, double* zhsc_2d_p, int* bl_type_ind_p, double* wvar_p, double* rhokm_bl_p, double* moist_flux_p, double* heat_flux_p, double* taux_p, double* tauy_p, double* surf_interp_p, double* ustar_p, double* ls_rain_2d_p, double* ls_snow_2d_p, double* conv_ppn_frac_p, double* dcfl_conv_p, double* dcff_conv_p, double* dbcf_conv_p, double* o3p_p, double* o1d_p, double* o3_p, double* nit_p, double* no_p, double* no3_p, double* lumped_n_p, double* n2o5_p, double* ho2no2_p, double* hono2_p, double* h2o2_p, double* ch4_p, double* co_p, double* hcho_p, double* meoo_p, double* meooh_p, double* h_p, double* oh_p, double* ho2_p, double* cl_p, double* cl2o2_p, double* clo_p, double* oclo_p, double* br_p, double* lumped_br_p, double* brcl_p, double* brono2_p, double* n2o_p, double* lumped_cl_p, double* hocl_p, double* hbr_p, double* hobr_p, double* clono2_p, double* cfcl3_p, double* cf2cl2_p, double* mebr_p, double* hono_p, double* c2h6_p, double* etoo_p, double* etooh_p, double* mecho_p, double* meco3_p, double* pan_p, double* c3h8_p, double* n_proo_p, double* i_proo_p, double* n_prooh_p, double* i_prooh_p, double* etcho_p, double* etco3_p, double* me2co_p, double* mecoch2oo_p, double* mecoch2ooh_p, double* ppan_p, double* meono2_p, double* c5h8_p, double* iso2_p, double* isooh_p, double* ison_p, double* macr_p, double* macro2_p, double* macrooh_p, double* mpan_p, double* hacet_p, double* mgly_p, double* nald_p, double* hcooh_p, double* meco3h_p, double* meco2h_p, double* h2_p, double* meoh_p, double* msa_p, double* nh3_p, double* cs2_p, double* csul_p, double* h2s_p, double* so3_p, double* passive_o3_p, double* age_of_air_p, double* dms_p, double* so2_p, double* h2so4_p, double* dmso_p, double* monoterpene_p, double* secondary_organic_p, double* n_nuc_sol_p, double* nuc_sol_su_p, double* nuc_sol_om_p, double* n_ait_sol_p, double* ait_sol_su_p, double* ait_sol_bc_p, double* ait_sol_om_p, double* n_acc_sol_p, double* acc_sol_su_p, double* acc_sol_bc_p, double* acc_sol_om_p, double* acc_sol_ss_p, double* n_cor_sol_p, double* cor_sol_su_p, double* cor_sol_bc_p, double* cor_sol_om_p, double* cor_sol_ss_p, double* n_ait_ins_p, double* ait_ins_bc_p, double* ait_ins_om_p, double* n_acc_ins_p, double* acc_ins_du_p, double* n_cor_ins_p, double* cor_ins_du_p, double* tnuc_p, V1<double>& lowest_cv_base, V1<double>& lowest_cv_top, V1<double>& cv_base, V1<double>& cv_top, V1<double>& pres_cv_base, V1<double>& pres_cv_top, V1<double>& pres_lowest_cv_base, V1<double>& pres_lowest_cv_top, V1<double>& lowest_cca_2d, V1<double>& entrain_up, V1<double>& entrain_down, V1<double>& detrain_up, V1<double>& detrain_down, V1<double>& massflux_up_half, int ndf_w3, int undf_w3, int* map_w3_p, int ndf_wth, int undf_wth, int* map_wth_p, int ndf_2d, int undf_2d, int* map_2d_p, int ndf_bl, int undf_bl, int* map_bl_p, int ndf_surf, int undf_surf, int* map_surf_p) {
  using aerosol_config_mod::glomap_mode;
  using aerosol_config_mod::glomap_mode_dust_and_clim;
  using bl_option_mod::max_tke;
  using cloud_inputs_mod::l_pc2_homog_conv_pressure;
  using cloud_inputs_mod::l_cloud_call_b4_conv;
  using cloud_inputs_mod::l_ensure_max_in_cloud_pc2;
  using cv_run_mod::l_mom;
  using cv_run_mod::l_conv_prog_dtheta;
  using cv_run_mod::l_conv_prog_dq;
  using jules_surface_mod::srf_ex_cnv_gust;
  using jules_surface_mod::ip_srfexwithcnv;
  using mphys_inputs_mod::l_mcr_qgraup;
  using mphys_inputs_mod::l_mcr_qrain;
  using mphys_inputs_mod::l_mcr_qcf2;
  using mphys_inputs_mod::l_mcr_precfrac;
  using mphys_inputs_mod::l_improve_precfrac_checks;
  using nlsizes_namelist_mod::row_length;
  using nlsizes_namelist_mod::rows;
  using nlsizes_namelist_mod::bl_levels;
  using planet_constants_mod::p_zero;
  using planet_constants_mod::kappa;
  using planet_constants_mod::planet_radius;
  using planet_constants_mod::g;
  using timestep_mod::timestep;
  using timestep_mod::recip_timestep;
  using comorph_constants_mod::l_init_constants;
  using comorph_constants_mod::l_turb_par_gen;
  using comorph_constants_mod::l_cv_rain;
  using comorph_constants_mod::l_cv_cf;
  using comorph_constants_mod::l_cv_snow;
  using comorph_constants_mod::l_cv_graup;
  using comorph_constants_mod::i_convcloud;
  using comorph_constants_mod::i_convcloud_liqonly;
  using comorph_constants_mod::l_spherical_coord;
  using calc_conv_incs_mod::i_call_save_before_conv;
  using calc_conv_incs_mod::i_call_diff_to_get_incs;
  using umprintmgr::newline;
  using constants_mod::rmdi;
  using timestepping_config_mod::outer_iterations;
  using microphysics_config_mod::prog_tnuc;
  using microphysics_config_mod::microphysics_casim;
  V1<double> rho_in_w3{rho_in_w3_p, 1};
  V1<double> rho_in_wth{rho_in_wth_p, 1};
  V1<double> wetrho_in_w3{wetrho_in_w3_p, 1};
  V1<double> wetrho_in_wth{wetrho_in_wth_p, 1};
  V1<double> exner_in_w3{exner_in_w3_p, 1};
  V1<double> exner_in_wth{exner_in_wth_p, 1};
  V1<double> delta{delta_p, 1};
  V1<double> theta_n{theta_n_p, 1};
  V1<double> u_in_w3{u_in_w3_p, 1};
  V1<double> v_in_w3{v_in_w3_p, 1};
  V1<double> w_in_wth{w_in_wth_p, 1};
  V1<double> theta_latest{theta_latest_p, 1};
  V1<double> u_in_w3_latest{u_in_w3_latest_p, 1};
  V1<double> v_in_w3_latest{v_in_w3_latest_p, 1};
  V1<double> height_w3{height_w3_p, 1};
  V1<double> height_wth{height_wth_p, 1};
  V1<double> dt_conv{dt_conv_p, 1};
  V1<double> dmv_conv{dmv_conv_p, 1};
  V1<double> dmcl_conv{dmcl_conv_p, 1};
  V1<double> dms_conv{dms_conv_p, 1};
  V1<double> du_conv{du_conv_p, 1};
  V1<double> dv_conv{dv_conv_p, 1};
  V1<double> conv_prog_dtheta{conv_prog_dtheta_p, 1};
  V1<double> conv_prog_dmv{conv_prog_dmv_p, 1};
  V1<double> mv_n{mv_n_p, 1};
  V1<double> mcl_n{mcl_n_p, 1};
  V1<double> mci_n{mci_n_p, 1};
  V1<double> mr_n{mr_n_p, 1};
  V1<double> mg_n{mg_n_p, 1};
  V1<double> ms_n{ms_n_p, 1};
  V1<double> m_v{m_v_p, 1};
  V1<double> m_cl{m_cl_p, 1};
  V1<double> m_ci{m_ci_p, 1};
  V1<double> m_r{m_r_p, 1};
  V1<double> m_g{m_g_p, 1};
  V1<double> m_s{m_s_p, 1};
  V1<double> cf_ice{cf_ice_p, 1};
  V1<double> cf_liq{cf_liq_p, 1};
  V1<double> cf_bulk{cf_bulk_p, 1};
  V1<double> cca{cca_p, 1};
  V1<double> ccw{ccw_p, 1};
  V1<double> precfrac{precfrac_p, 1};
  V1<double> cf_liq_n{cf_liq_n_p, 1};
  V1<double> cf_fro_n{cf_fro_n_p, 1};
  V1<double> cf_bulk_n{cf_bulk_n_p, 1};
  V1<double> cape_diluted{cape_diluted_p, 1};
  V1<double> cca_2d{cca_2d_p, 1};
  V1<double> dd_mf_cb{dd_mf_cb_p, 1};
  V1<double> massflux_up{massflux_up_p, 1};
  V1<double> massflux_down{massflux_down_p, 1};
  V1<double> tke_bl{tke_bl_p, 1};
  V1<double> pressure_inc_env{pressure_inc_env_p, 1};
  V1<double> zh_2d{zh_2d_p, 1};
  V1<double> zh_nonloc{zh_nonloc_p, 1};
  V1<double> inv_depth{inv_depth_p, 1};
  V1<double> zhsc_2d{zhsc_2d_p, 1};
  V1<int> bl_type_ind{bl_type_ind_p, 1};
  V1<double> wvar{wvar_p, 1};
  V1<double> rhokm_bl{rhokm_bl_p, 1};
  V1<double> moist_flux{moist_flux_p, 1};
  V1<double> heat_flux{heat_flux_p, 1};
  V1<double> taux{taux_p, 1};
  V1<double> tauy{tauy_p, 1};
  V1<double> surf_interp{surf_interp_p, 1};
  V1<double> ustar{ustar_p, 1};
  V1<double> ls_rain_2d{ls_rain_2d_p, 1};
  V1<double> ls_snow_2d{ls_snow_2d_p, 1};
  V1<double> conv_ppn_frac{conv_ppn_frac_p, 1};
  V1<double> dcfl_conv{dcfl_conv_p, 1};
  V1<double> dcff_conv{dcff_conv_p, 1};
  V1<double> dbcf_conv{dbcf_conv_p, 1};
  V1<double> o3p{o3p_p, 1};
  V1<double> o1d{o1d_p, 1};
  V1<double> o3{o3_p, 1};
  V1<double> nit{nit_p, 1};
  V1<double> no{no_p, 1};
  V1<double> no3{no3_p, 1};
  V1<double> lumped_n{lumped_n_p, 1};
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
  V1<double> brcl{brcl_p, 1};
  V1<double> brono2{brono2_p, 1};
  V1<double> n2o{n2o_p, 1};
  V1<double> lumped_cl{lumped_cl_p, 1};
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
  V1<double> tnuc{tnuc_p, 1};
  V2<int> map_w3{map_w3_p, 1, (ndf_w3), 1, (seg_len)};
  V2<int> map_wth{map_wth_p, 1, (ndf_wth), 1, (seg_len)};
  V2<int> map_2d{map_2d_p, 1, (ndf_2d), 1, (seg_len)};
  V2<int> map_bl{map_bl_p, 1, (ndf_bl), 1, (seg_len)};
  V2<int> map_surf{map_surf_p, 1, (ndf_surf), 1, (seg_len)};
  const std::string routinename = "conv_comorph_kernel";
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int n = uninit_value<int>();
  [[maybe_unused]] int segments = uninit_value<int>();
  [[maybe_unused]] int n_conv_levels = uninit_value<int>();
  [[maybe_unused]] int ntra_fld = uninit_value<int>();
  [[maybe_unused]] lg l_tracer = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] double decay_amount = uninit_value<double>();
  [[maybe_unused]] double interp = uninit_value<double>();
  [[maybe_unused]] A3<double> rho_wet(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> rho_dry(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> z_rho(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> z_theta(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> rho_wet_tq(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> rho_dry_tq(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> r_rho_levels(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> theta_conv(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> q_conv(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> qcl_conv(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> qcf_conv(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> dtheta_conv(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> qrain_conv(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> qcf2_conv(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> qgraup_conv(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> cf_liquid_conv(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> cf_frozen_conv(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> bulk_cf_conv(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> u_conv(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> v_conv(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> dubydt_p(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> dvbydt_p(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> tnuc_new(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> cca_3d0(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> ccw_3d0(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> cca_3d(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> ccw_3d(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> p_theta_levels(1, row_length, 1, rows, 0, nlayers);
  [[maybe_unused]] A3<double> w(1, row_length, 1, rows, 0, nlayers);
  [[maybe_unused]] A3<double> r_theta_levels(1, row_length, 1, rows, 0, nlayers);
  [[maybe_unused]] A3<double> exner_theta_levels(1, row_length, 1, rows, 0, nlayers);
  [[maybe_unused]] A3<double> p_rho_levels(1, row_length, 1, rows, 1, (nlayers + 1));
  [[maybe_unused]] A3<double> r_sq_fact(1, row_length, 1, rows, 1, (nlayers - 1));
  [[maybe_unused]] A2<double> zh(1, row_length, 1, rows);
  [[maybe_unused]] A2<int> lcbase(1, row_length, 1, rows);
  [[maybe_unused]] A2<int> ccb(1, row_length, 1, rows);
  [[maybe_unused]] A2<int> cct(1, row_length, 1, rows);
  [[maybe_unused]] A2<int> lctop(1, row_length, 1, rows);
  [[maybe_unused]] A2<int> ccb0(1, row_length, 1, rows);
  [[maybe_unused]] A2<int> cct0(1, row_length, 1, rows);
  [[maybe_unused]] A2<int> lcbase0(1, row_length, 1, rows);
  [[maybe_unused]] A4<double> tot_tracer;
  [[maybe_unused]] int ukca_errcode = uninit_value<int>();
  [[maybe_unused]] V1<std::string> ukca_tracer_names;
  A1<std::string> local_dust_tracer_list = mk1<std::string>(1, {std::string("Acc_INS_N "), std::string("Acc_INS_DU"), std::string("Cor_INS_N "), std::string("Cor_INS_DU")});
  [[maybe_unused]] A3<double> fqw(1, row_length, 1, rows, 1, bl_levels);
  [[maybe_unused]] A3<double> ftl(1, row_length, 1, rows, 1, bl_levels);
  fields_type fields_n;
  fields_type fields_np1;
  grid_type grid;
  turb_type turb;
  cloudfracs_type cloudfracs;
  comorph_diags_type comorph_diags;
  [[maybe_unused]] A3<double> u_th_n(1, row_length, 1, rows, 1, (nlayers - 1));
  [[maybe_unused]] A3<double> v_th_n(1, row_length, 1, rows, 1, (nlayers - 1));
  [[maybe_unused]] A3<double> u_th_np1(1, row_length, 1, rows, 1, (nlayers - 1));
  [[maybe_unused]] A3<double> v_th_np1(1, row_length, 1, rows, 1, (nlayers - 1));
  [[maybe_unused]] A3<double> w_work(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> u_p(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> v_p(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> r_w(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> q_inc(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> qcl_inc(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> qcf_inc(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> qcf2_inc(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> qrain_inc(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> qgraup_inc(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> cf_liquid_inc(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> cf_frozen_inc(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> bulk_cf_inc(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> temperature_n(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> precfrac_star(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> q_prec_b4;
  [[maybe_unused]] A3<double> frac_bulk_conv;
  [[maybe_unused]] V3<double> cca_bulk;
  [[maybe_unused]] A2<double> zh_eff(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> dzh(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> zhnl(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> zhsc(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> bl_type_7(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> zh_homog(1, row_length, 1, rows);
  [[maybe_unused]] int k_zh_eff = uninit_value<int>();
  [[maybe_unused]] A3<double> w_var_rh;
  [[maybe_unused]] A3<double> fu_rh;
  [[maybe_unused]] A3<double> fv_rh;
  [[maybe_unused]] A3<double> turb_len(1, row_length, 1, rows, 1, bl_levels);
  [[maybe_unused]] A3<double> bl_w_var(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A2<double> fb_surf(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> u_s(1, row_length, 1, rows);
  [[maybe_unused]] A3<double> taux_p__(1, row_length, 1, rows, 0, (bl_levels - 1));
  [[maybe_unused]] A3<double> tauy_p__(1, row_length, 1, rows, 0, (bl_levels - 1));
  [[maybe_unused]] A3<double> rhokm(1, row_length, 1, rows, 0, (bl_levels - 1));
  [[maybe_unused]] A2<double> ls_rain(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> ls_snow(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> delta_x(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> par_radius_amp_um(1, row_length, 1, rows);
  [[maybe_unused]] lg l_temporary_rain = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_temporary_snow = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_temporary_graup = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] A3<double> q_rain_work;
  [[maybe_unused]] A3<double> q_snow_work;
  [[maybe_unused]] A3<double> q_graup_work;
  [[maybe_unused]] A3<double> cf_liquid_n(1, row_length, 1, rows, 0, nlayers);
  [[maybe_unused]] A3<double> cf_frozen_n(1, row_length, 1, rows, 0, nlayers);
  [[maybe_unused]] A3<double> bulk_cf_n(1, row_length, 1, rows, 0, nlayers);
  [[maybe_unused]] A3<double> qv_n(1, row_length, 1, rows, 0, nlayers);
  [[maybe_unused]] A3<double> qcl_n(1, row_length, 1, rows, 0, nlayers);
  [[maybe_unused]] A3<double> qcf_n(1, row_length, 1, rows, 0, nlayers);
  [[maybe_unused]] A3<double> qcf2_n(1, row_length, 1, rows, 0, nlayers);
  [[maybe_unused]] A3<double> qr_n(1, row_length, 1, rows, 0, nlayers);
  [[maybe_unused]] A3<double> qgr_n(1, row_length, 1, rows, 0, nlayers);
  [[maybe_unused]] int i_field = uninit_value<int>();
  [[maybe_unused]] A2<double> cclwp(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> cclwp0(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> cca_2d_loc(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> lcca(1, row_length, 1, rows);
  [[maybe_unused]] double cv_qw_sink = uninit_value<double>();
  [[maybe_unused]] A2<double> cape_dil(1, row_length, 1, rows);
  [[maybe_unused]] A3<double> up_flux_half(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> down_flux_half(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> ent_up;
  [[maybe_unused]] A3<double> ent_down;
  [[maybe_unused]] A3<double> det_up;
  [[maybe_unused]] A3<double> det_down;
  [[maybe_unused]] A3<double> pres_inc_env;
  { const int _e1 = row_length;
  for (i = 1; i <= _e1; ++i) {
    { const int _e2 = nlayers;
    for (k = 0; k <= _e2; ++k) {
      w(i, 1, k) = w_in_wth((map_wth(1, i) + k));
      p_theta_levels(i, 1, k) = (p_zero * frpow((exner_in_wth((map_wth(1, i) + k))), ((1.0 / kappa))));
      exner_theta_levels(i, 1, k) = exner_in_wth((map_wth(1, i) + k));
      r_theta_levels(i, 1, k) = (height_wth((map_wth(1, i) + k)) + planet_radius);
    } }
    { const int _e3 = nlayers;
    for (k = 1; k <= _e3; ++k) {
      rho_wet_tq(i, 1, k) = wetrho_in_wth((map_wth(1, i) + k));
      rho_wet(i, 1, k) = wetrho_in_w3(((map_w3(1, i) + k) - 1));
      rho_dry_tq(i, 1, k) = rho_in_wth((map_wth(1, i) + k));
      rho_dry(i, 1, k) = rho_in_w3(((map_w3(1, i) + k) - 1));
      p_rho_levels(i, 1, k) = (p_zero * frpow((exner_in_w3(((map_w3(1, i) + k) - 1))), ((1.0 / kappa))));
      r_rho_levels(i, 1, k) = (height_w3(((map_w3(1, i) + k) - 1)) + planet_radius);
      z_rho(i, 1, k) = (r_rho_levels(i, 1, k) - r_theta_levels(i, 1, 0));
      z_theta(i, 1, k) = (r_theta_levels(i, 1, k) - r_theta_levels(i, 1, 0));
    } }
    p_rho_levels(i, 1, 1) = p_theta_levels(i, 1, 0);
    p_rho_levels(i, 1, (nlayers + 1)) = 0.0;
  } }
  { const int _e4 = row_length;
  for (i = 1; i <= _e4; ++i) {
    zh(i, 1) = zh_2d(map_2d(1, i));
    zhnl(i, 1) = zh_nonloc(map_2d(1, i));
    dzh(i, 1) = inv_depth(map_2d(1, i));
    zhsc(i, 1) = zhsc_2d(map_2d(1, i));
    bl_type_7(i, 1) = bl_type_ind((map_bl(1, i) + 6));
  } }
  if ((glomap_mode == glomap_mode_dust_and_clim)) {
    ukca_tracer_names = local_dust_tracer_list.view();
    l_tracer = true;
  } else {
    ukca_errcode = 1;  // no UKCA tracers in this configuration (errcode /= 0)
    l_tracer = ((ukca_errcode == 0));
  }
  if (l_tracer) {
    ntra_fld = ukca_tracer_names.size();
  } else {
    ntra_fld = 1;
  }
  if ((outer != outer_iterations)) {
    l_tracer = false;
  }
  segments = 1;
  n_conv_levels = (nlayers - 1);
  { const int _e5 = row_length;
  for (i = 1; i <= _e5; ++i) {
    { const int _e6 = nlayers;
    for (k = 1; k <= _e6; ++k) {
      theta_conv(i, 1, k) = theta_latest((map_wth(1, i) + k));
      q_conv(i, 1, k) = m_v((map_wth(1, i) + k));
      qcl_conv(i, 1, k) = m_cl((map_wth(1, i) + k));
      qv_n(i, 1, k) = mv_n((map_wth(1, i) + k));
      qcl_n(i, 1, k) = mcl_n((map_wth(1, i) + k));
      cf_liquid_conv(i, 1, k) = cf_liq((map_wth(1, i) + k));
      cf_frozen_conv(i, 1, k) = cf_ice((map_wth(1, i) + k));
      bulk_cf_conv(i, 1, k) = cf_bulk((map_wth(1, i) + k));
      cf_liquid_n(i, 1, k) = cf_liq_n((map_wth(1, i) + k));
      cf_frozen_n(i, 1, k) = cf_fro_n((map_wth(1, i) + k));
      bulk_cf_n(i, 1, k) = cf_bulk_n((map_wth(1, i) + k));
    } }
  } }
  { const int _e7 = row_length;
  for (i = 1; i <= _e7; ++i) {
    { const int _e8 = nlayers;
    for (k = 1; k <= _e8; ++k) {
      qcf_conv(i, 1, k) = m_s((map_wth(1, i) + k));
      qcf_n(i, 1, k) = ms_n((map_wth(1, i) + k));
    } }
  } }
  if (microphysics_casim) {
    throw std::runtime_error("conv_comorph_code: lines 1358-1363 not ported (not run in the BOMEX reference)");
  }
  if (l_mcr_qrain) {
    { const int _e9 = row_length;
    for (i = 1; i <= _e9; ++i) {
      { const int _e10 = nlayers;
      for (k = 1; k <= _e10; ++k) {
        qrain_conv(i, 1, k) = m_r((map_wth(1, i) + k));
        qr_n(i, 1, k) = mr_n((map_wth(1, i) + k));
      } }
    } }
  }
  if (l_mcr_qgraup) {
    { const int _e11 = row_length;
    for (i = 1; i <= _e11; ++i) {
      { const int _e12 = nlayers;
      for (k = 1; k <= _e12; ++k) {
        qgraup_conv(i, 1, k) = m_g((map_wth(1, i) + k));
        qgr_n(i, 1, k) = mg_n((map_wth(1, i) + k));
      } }
    } }
  }
  if (l_mom) {
    { const int _e13 = row_length;
    for (i = 1; i <= _e13; ++i) {
      { const int _e14 = nlayers;
      for (k = 1; k <= _e14; ++k) {
        u_p(i, 1, k) = u_in_w3(((map_w3(1, i) + k) - 1));
        v_p(i, 1, k) = v_in_w3(((map_w3(1, i) + k) - 1));
        u_conv(i, 1, k) = u_in_w3_latest(((map_w3(1, i) + k) - 1));
        v_conv(i, 1, k) = v_in_w3_latest(((map_w3(1, i) + k) - 1));
      } }
    } }
  }
  if (((outer == outer_iterations) && l_tracer)) {
    throw std::runtime_error("conv_comorph_code: lines 1396-1961 not ported (not run in the BOMEX reference)");
  }
  if (prog_tnuc) {
    throw std::runtime_error("conv_comorph_code: lines 1968-1972 not ported (not run in the BOMEX reference)");
  }
  if ((!l_init_constants)) {
    set_constants_from_um(n_conv_levels, ntra_fld, 1);
  }
  calc_conv_incs(i_call_save_before_conv, ptr(z_theta), ptr(z_rho), ptr(u_p), ptr(v_p), ptr(u_conv), ptr(v_conv), ptr(w), ptr(w_work), ptr(u_th_n), ptr(v_th_n), ptr(u_th_np1), ptr(v_th_np1), ptr(theta_conv), ptr(q_conv), ptr(qcl_conv), ptr(qcf_conv), ptr(qcf2_conv), ptr(qrain_conv), ptr(qgraup_conv), ptr(cf_liquid_conv), ptr(cf_frozen_conv), ptr(bulk_cf_conv), ptr(dubydt_p), ptr(dvbydt_p), ptr(r_w), ptr(dtheta_conv), ptr(q_inc), ptr(qcl_inc), ptr(qcf_inc), ptr(qcf2_inc), ptr(qrain_inc), ptr(qgraup_inc), ptr(cf_liquid_inc), ptr(cf_frozen_inc), ptr(bulk_cf_inc));
  { const int _e15 = nlayers;
  for (k = 1; k <= _e15; ++k) {
    { const int _e16 = row_length;
    for (i = 1; i <= _e16; ++i) {
      temperature_n(i, 1, k) = (theta_n((map_wth(1, i) + k)) * exner_theta_levels(i, 1, k));
      theta_conv(i, 1, k) = (theta_conv(i, 1, k) * exner_theta_levels(i, 1, k));
    } }
  } }
  { const int _e17 = row_length;
  for (i = 1; i <= _e17; ++i) {
    { const int _e18 = nlayers;
    for (k = 1; k <= _e18; ++k) {
      cca_3d0(i, 1, k) = cca((map_wth(1, i) + k));
      ccw_3d0(i, 1, k) = ccw((map_wth(1, i) + k));
    } }
  } }
  { const int _e19 = row_length;
  for (i = 1; i <= _e19; ++i) {
    { const int _e20 = nlayers;
    for (k = 1; k <= _e20; ++k) {
      precfrac_star(i, 1, k) = precfrac((map_wth(1, i) + k));
    } }
  } }
  if ((((!((l_cloud_call_b4_conv && l_ensure_max_in_cloud_pc2)))) || ((l_mcr_precfrac && ((!l_improve_precfrac_checks)))))) {
    fracs_consistency(ptr(qcl_conv), ptr(qcf_conv), ptr(qcf2_conv), ptr(qrain_conv), ptr(qgraup_conv), ptr(cf_liquid_conv), ptr(cf_frozen_conv), ptr(bulk_cf_conv), ptr(precfrac_star));
  }
  if ((i_convcloud == i_convcloud_liqonly)) {
    frac_bulk_conv = A3<double>(1, row_length, 1, rows, 1, nlayers);
    cca_bulk = frac_bulk_conv.view();
  } else {
    throw std::runtime_error("conv_comorph_code: lines 2064-2066 not ported (not run in the BOMEX reference)");
  }
  if ((l_mcr_qrain && l_mcr_precfrac)) {
    q_prec_b4 = A3<double>(1, row_length, 1, rows, 1, nlayers);
    conv_update_precfrac(i_call_save_before_conv, n_conv_levels, ptr(qrain_conv), ptr(qgraup_conv), ptr(cca_bulk), ptr(q_prec_b4), ptr(precfrac_star));
  }
  { const int _e21 = row_length;
  for (i = 1; i <= _e21; ++i) {
    z_rho(i, 1, 1) = 0.0;
  } }
  { const int _e22 = row_length;
  for (i = 1; i <= _e22; ++i) {
    zh_eff(i, 1) = fmax2((zhnl(i, 1) + fmax2(dzh(i, 1), 0.0)), zh(i, 1));
    if ((bl_type_7(i, 1) == 1.0)) {
      zh_eff(i, 1) = fmax2(zh_eff(i, 1), zhsc(i, 1));
    }
    k_zh_eff = 0;
    { const int _e23 = (nlayers - 1);
    for (k = 1; k <= _e23; ++k) {
      if (((zh_eff(i, 1) >= z_rho(i, 1, k)) && (zh_eff(i, 1) < z_rho(i, 1, (k + 1))))) {
        k_zh_eff = k;
      }
    } }
    zh_homog(i, 1) = z_rho(i, 1, (k_zh_eff + 1));
  } }
  if (l_turb_par_gen) {
    w_var_rh = A3<double>(1, row_length, 1, rows, 1, bl_levels);
    fu_rh = A3<double>(1, row_length, 1, rows, 1, bl_levels);
    fv_rh = A3<double>(1, row_length, 1, rows, 1, bl_levels);
    { const int _e24 = row_length;
    for (i = 1; i <= _e24; ++i) {
      { const int _e25 = bl_levels;
      for (k = 1; k <= _e25; ++k) {
        bl_w_var(i, 1, k) = wvar((map_wth(1, i) + k));
        rhokm(i, 1, (k - 1)) = rhokm_bl(((map_wth(1, i) + k) - 1));
        ftl(i, 1, k) = heat_flux(((map_w3(1, i) + k) - 1));
        fqw(i, 1, k) = moist_flux(((map_w3(1, i) + k) - 1));
        taux_p__(i, 1, (k - 1)) = taux(((map_w3(1, i) + k) - 1));
        tauy_p__(i, 1, (k - 1)) = tauy(((map_w3(1, i) + k) - 1));
      } }
    } }
    { const int _e26 = row_length;
    for (i = 1; i <= _e26; ++i) {
      fb_surf(i, 1) = surf_interp((map_surf(1, i) + 6));
      u_s(i, 1) = ustar(map_2d(1, i));
      ls_rain(i, 1) = ls_rain_2d(map_2d(1, i));
      ls_snow(i, 1) = ls_snow_2d(map_2d(1, i));
      delta_x(i, 1) = delta(map_wth(1, i));
    } }
    interp_turb(ptr(z_rho), ptr(z_theta), ptr(bl_w_var), ptr(fb_surf), ptr(zh), ptr(u_s), ptr(taux_p__), ptr(tauy_p__), ptr(w_var_rh), ptr(fu_rh), ptr(fv_rh));
    { const int _e27 = bl_levels;
    for (k = 1; k <= _e27; ++k) {
      { const int _e28 = row_length;
      for (i = 1; i <= _e28; ++i) {
        fu_rh(i, 1, k) = (-(fu_rh(i, 1, k) / rho_wet(i, 1, k)));
        fv_rh(i, 1, k) = (-(fv_rh(i, 1, k) / rho_wet(i, 1, k)));
        ftl(i, 1, k) = (ftl(i, 1, k) / rho_dry(i, 1, k));
        fqw(i, 1, k) = (fqw(i, 1, k) / rho_dry(i, 1, k));
      } }
    } }
    calc_turb_len(ptr(zh_eff), ptr(z_theta), ptr(z_rho), ptr(rho_wet_tq), ptr(qv_n), ptr(rhokm), ptr(bl_w_var), ptr(ls_rain), ptr(ls_snow), ptr(w), ptr(delta_x), ptr(delta_x), ptr(turb_len), ptr(par_radius_amp_um));
    limit_turb_perts(ptr(z_theta), ptr(z_rho), ptr(p_theta_levels), ptr(theta_conv), ptr(ftl), ptr(fqw), ptr(fu_rh), ptr(fv_rh), ptr(w_var_rh));
  }
  if (((((!l_cv_cf)) || ((l_mcr_qrain && ((!l_cv_rain))))) || ((l_mcr_qgraup && ((!l_cv_graup)))))) {
    raise_fatal(std::string(routinename), std::string((std::string((std::string((std::string((std::string("At least one condensed water species is switched ") + std::string("on in LFRic but switched off in CoMorph."))) + std::string(newline))) + std::string("Code has not yet been implemented to handle this "))) + std::string("combination consistently."))));
  }
  l_temporary_rain = (l_cv_rain && ((!l_mcr_qrain)));
  l_temporary_snow = (l_cv_snow && ((!l_mcr_qcf2)));
  l_temporary_graup = (l_cv_graup && ((!l_mcr_qgraup)));
  if (l_temporary_rain) {
    throw std::runtime_error("conv_comorph_code: lines 2230-2231 not ported (not run in the BOMEX reference)");
  }
  if (l_temporary_snow) {
    throw std::runtime_error("conv_comorph_code: lines 2234-2235 not ported (not run in the BOMEX reference)");
  }
  if (l_temporary_graup) {
    throw std::runtime_error("conv_comorph_code: lines 2238-2239 not ported (not run in the BOMEX reference)");
  }
  if ((l_mcr_qcf2 && ((!l_cv_snow)))) {
    throw std::runtime_error("conv_comorph_code: lines 2245-2247 not ported (not run in the BOMEX reference)");
  }
  assign_fields(ptr(z_theta), ptr(z_rho), ptr(p_theta_levels), ptr(p_rho_levels), ptr(r_theta_levels), ptr(rho_dry_tq), ptr(w_var_rh), ptr(ftl), ptr(fqw), ptr(fu_rh), ptr(fv_rh), ptr(turb_len), ptr(par_radius_amp_um), ptr(zh_homog), ptr(cca_3d), ptr(ccw_3d), ptr(frac_bulk_conv), ptr(u_th_n), ptr(v_th_n), ptr(w), ptr(temperature_n), ptr(qv_n), ptr(qcl_n), ptr(qcf_n), ptr(qcf2_n), ptr(qr_n), ptr(qgr_n), ptr(cf_liquid_n), ptr(cf_frozen_n), ptr(bulk_cf_n), ptr(u_th_np1), ptr(v_th_np1), ptr(w_work), ptr(theta_conv), ptr(q_conv), ptr(qcl_conv), ptr(qcf_conv), ptr(qcf2_conv), ptr(qrain_conv), ptr(qgraup_conv), ptr(cf_liquid_conv), ptr(cf_frozen_conv), ptr(bulk_cf_conv), ptr(precfrac_star), l_temporary_snow, l_temporary_rain, l_temporary_graup, q_snow_work, q_rain_work, q_graup_work, grid, turb, cloudfracs, fields_n, fields_np1);
  if (l_tracer) {
    throw std::runtime_error("conv_comorph_code: lines 2278-2283 not ported (not run in the BOMEX reference)");
  }
  comorph_diags.updraft_diags_2d.mfw_cape.request.x_y = true;
  comorph_diags.updraft_diags_2d.mfw_cape.field_2d = cape_dil.view();
  comorph_diags.updraft.par.massflux_d.request.x_y_z = true;
  comorph_diags.updraft.par.massflux_d.field_3d = up_flux_half.view();
  comorph_diags.dndraft.par.massflux_d.request.x_y_z = true;
  comorph_diags.dndraft.par.massflux_d.field_3d = down_flux_half.view();
  if ((outer == outer_iterations)) {
    if ((!(entrain_up.p == nullptr))) {
      ent_up = A3<double>(1, row_length, 1, rows, 1, nlayers);
      comorph_diags.updraft.plume_model.ent_mass_d.request.x_y_z = true;
      comorph_diags.updraft.plume_model.ent_mass_d.field_3d = ent_up.view();
    }
    if ((!(entrain_down.p == nullptr))) {
      ent_down = A3<double>(1, row_length, 1, rows, 1, nlayers);
      comorph_diags.dndraft.plume_model.ent_mass_d.request.x_y_z = true;
      comorph_diags.dndraft.plume_model.ent_mass_d.field_3d = ent_down.view();
    }
    if ((!(detrain_up.p == nullptr))) {
      det_up = A3<double>(1, row_length, 1, rows, 1, nlayers);
      comorph_diags.updraft.plume_model.det_mass_d.request.x_y_z = true;
      comorph_diags.updraft.plume_model.det_mass_d.field_3d = det_up.view();
    }
    if ((!(detrain_down.p == nullptr))) {
      det_down = A3<double>(1, row_length, 1, rows, 1, nlayers);
      comorph_diags.dndraft.plume_model.det_mass_d.request.x_y_z = true;
      comorph_diags.dndraft.plume_model.det_mass_d.field_3d = det_down.view();
    }
  }
  if (l_pc2_homog_conv_pressure) {
    pres_inc_env = A3<double>(1, row_length, 1, rows, 1, nlayers);
    comorph_diags.pressure_incr_env.request.x_y_z = true;
    comorph_diags.pressure_incr_env.field_3d = pres_inc_env.view();
  }
  comorph_ctl(l_tracer, segments, grid, turb, cloudfracs, fields_n, fields_np1, comorph_diags);
  grid_nullify(grid);
  turb_nullify(turb);
  cloudfracs_nullify(cloudfracs);
  fields_nullify(fields_n);
  fields_nullify(fields_np1);
  if (l_tracer) fields_np1.tracers = decltype(fields_np1.tracers)();
  { const int _e29 = row_length;
  for (i = 1; i <= _e29; ++i) {
    z_rho(i, 1, 1) = (r_rho_levels(i, 1, 1) - r_theta_levels(i, 1, 0));
  } }
  { const int _e30 = nlayers;
  for (k = 1; k <= _e30; ++k) {
    { const int _e31 = row_length;
    for (i = 1; i <= _e31; ++i) {
      theta_conv(i, 1, k) = (theta_conv(i, 1, k) / exner_theta_levels(i, 1, k));
    } }
  } }
  if (l_temporary_rain) {
    throw std::runtime_error("conv_comorph_code: lines 2398-2402 not ported (not run in the BOMEX reference)");
  }
  if (l_temporary_snow) {
    throw std::runtime_error("conv_comorph_code: lines 2407-2411 not ported (not run in the BOMEX reference)");
  }
  if (l_temporary_graup) {
    throw std::runtime_error("conv_comorph_code: lines 2416-2420 not ported (not run in the BOMEX reference)");
  }
  if (l_temporary_graup) q_graup_work = decltype(q_graup_work)();
  if (l_temporary_snow) q_snow_work = decltype(q_snow_work)();
  if (l_temporary_rain) q_rain_work = decltype(q_rain_work)();
  if ((l_mcr_qcf2 && ((!l_cv_snow)))) {
    throw std::runtime_error("conv_comorph_code: lines 2435-2437 not ported (not run in the BOMEX reference)");
  }
  if ((l_mcr_qrain && l_mcr_precfrac)) {
    conv_update_precfrac(i_call_diff_to_get_incs, n_conv_levels, ptr(qrain_conv), ptr(qgraup_conv), ptr(cca_bulk), ptr(q_prec_b4), ptr(precfrac_star));
    q_prec_b4 = decltype(q_prec_b4)();
  }
  fracs_consistency(ptr(qcl_conv), ptr(qcf_conv), ptr(qcf2_conv), ptr(qrain_conv), ptr(qgraup_conv), ptr(cf_liquid_conv), ptr(cf_frozen_conv), ptr(bulk_cf_conv), ptr(precfrac_star));
  { const int _e32 = row_length;
  for (i = 1; i <= _e32; ++i) {
    { const int _e33 = nlayers;
    for (k = 1; k <= _e33; ++k) {
      precfrac((map_wth(1, i) + k)) = precfrac_star(i, 1, k);
    } }
    precfrac((map_wth(1, i) + 0)) = precfrac((map_wth(1, i) + 1));
  } }
  if (l_turb_par_gen) {
    fv_rh = decltype(fv_rh)();
    fu_rh = decltype(fu_rh)();
    w_var_rh = decltype(w_var_rh)();
  }
  comorph_conv_cloud_extras(n_conv_levels, ptr(rho_dry_tq), ptr(rho_wet_tq), ptr(r_theta_levels), ptr(r_rho_levels), ptr(cca_3d), ptr(ccw_3d), ptr(cca_bulk), ptr(cclwp), ptr(cca_2d_loc), ptr(lcca), ptr(ccb), ptr(cct), ptr(lcbase), ptr(lctop), ptr(cca_3d0), ptr(ccw_3d0), ptr(cclwp0), ptr(ccb0), ptr(cct0), ptr(lcbase0));
  calc_conv_incs(i_call_diff_to_get_incs, ptr(z_theta), ptr(z_rho), ptr(u_p), ptr(v_p), ptr(u_conv), ptr(v_conv), ptr(w), ptr(w_work), ptr(u_th_n), ptr(v_th_n), ptr(u_th_np1), ptr(v_th_np1), ptr(theta_conv), ptr(q_conv), ptr(qcl_conv), ptr(qcf_conv), ptr(qcf2_conv), ptr(qrain_conv), ptr(qgraup_conv), ptr(cf_liquid_conv), ptr(cf_frozen_conv), ptr(bulk_cf_conv), ptr(dubydt_p), ptr(dvbydt_p), ptr(r_w), ptr(dtheta_conv), ptr(q_inc), ptr(qcl_inc), ptr(qcf_inc), ptr(qcf2_inc), ptr(qrain_inc), ptr(qgraup_inc), ptr(cf_liquid_inc), ptr(cf_frozen_inc), ptr(bulk_cf_inc));
  if ((l_mcr_qcf2 && ((!l_cv_snow)))) {
    throw std::runtime_error("conv_comorph_code: lines 2507-2509 not ported (not run in the BOMEX reference)");
  }
  cca_bulk = decltype(cca_bulk){};
  frac_bulk_conv = decltype(frac_bulk_conv)();
  { const int _e34 = row_length;
  for (i = 1; i <= _e34; ++i) {
    cca_2d(map_2d(1, i)) = cca_2d_loc(i, 1);
    cape_diluted(map_2d(1, i)) = cape_dil(i, 1);
  } }
  if ((outer == outer_iterations)) {
    if ((!(lowest_cca_2d.p == nullptr))) {
      { const int _e35 = row_length;
      for (i = 1; i <= _e35; ++i) {
        lowest_cca_2d(map_2d(1, i)) = lcca(i, 1);
      } }
    }
    if (l_spherical_coord) {
      { const int _e36 = row_length;
      for (i = 1; i <= _e36; ++i) {
        { const int _e37 = (nlayers - 1);
        for (k = 1; k <= _e37; ++k) {
          r_sq_fact(i, 1, k) = fipow(((r_theta_levels(i, 1, k) / r_theta_levels(i, 1, 0))), 2);
        } }
      } }
    } else {
      for (int _i40 = 1; _i40 <= (nlayers - 1); ++_i40)
        for (int _i39 = 1; _i39 <= rows; ++_i39)
          for (int _i38 = 1; _i38 <= row_length; ++_i38)
            r_sq_fact(_i38, _i39, _i40) = 1.0;
    }
    { const int _e41 = row_length;
    for (i = 1; i <= _e41; ++i) {
      cv_qw_sink = (-(((rho_dry_tq(i, 1, 1) * z_rho(i, 1, 2)) * r_sq_fact(i, 1, 1)) * ((q_inc(i, 1, 1) + qcl_inc(i, 1, 1)))));
      { const int _e42 = (nlayers - 1);
      for (k = 2; k <= _e42; ++k) {
        cv_qw_sink = (cv_qw_sink - (((rho_dry_tq(i, 1, k) * ((z_rho(i, 1, (k + 1)) - z_rho(i, 1, k)))) * r_sq_fact(i, 1, k)) * ((q_inc(i, 1, k) + qcl_inc(i, 1, k)))));
      } }
      cv_qw_sink = (cv_qw_sink * recip_timestep);
      if ((cv_qw_sink > 0.0)) {
        conv_ppn_frac(map_2d(1, i)) = (cv_qw_sink / ((cv_qw_sink + conv_ppn_frac(map_2d(1, i)))));
      } else {
        conv_ppn_frac(map_2d(1, i)) = 0.0;
      }
    } }
  }
  { const int _e43 = nlayers;
  for (k = 1; k <= _e43; ++k) {
    { const int _e44 = row_length;
    for (i = 1; i <= _e44; ++i) {
      dt_conv((map_wth(1, i) + k)) = (dtheta_conv(i, 1, k) * exner_theta_levels(i, 1, k));
      dmv_conv((map_wth(1, i) + k)) = q_inc(i, 1, k);
      dmcl_conv((map_wth(1, i) + k)) = qcl_inc(i, 1, k);
      dms_conv((map_wth(1, i) + k)) = qcf_inc(i, 1, k);
    } }
  } }
  if (microphysics_casim) {
    throw std::runtime_error("conv_comorph_code: lines 2573-2578 not ported (not run in the BOMEX reference)");
  }
  if (l_mcr_qrain) {
    { const int _e45 = row_length;
    for (i = 1; i <= _e45; ++i) {
      { const int _e46 = nlayers;
      for (k = 1; k <= _e46; ++k) {
        m_r((map_wth(1, i) + k)) = qrain_conv(i, 1, k);
      } }
      m_r((map_wth(1, i) + 0)) = m_r((map_wth(1, i) + 1));
    } }
  }
  if (l_mcr_qgraup) {
    { const int _e47 = row_length;
    for (i = 1; i <= _e47; ++i) {
      { const int _e48 = nlayers;
      for (k = 1; k <= _e48; ++k) {
        m_g((map_wth(1, i) + k)) = qgraup_conv(i, 1, k);
      } }
      m_g((map_wth(1, i) + 0)) = m_g((map_wth(1, i) + 1));
    } }
  }
  for (int _i49 = 1; _i49 <= row_length; ++_i49)
    up_flux_half(_i49, 1, nlayers) = 0.0;
  if ((!(massflux_up_half.p == nullptr))) {
    { const int _e50 = nlayers;
    for (k = 1; k <= _e50; ++k) {
      { const int _e51 = row_length;
      for (i = 1; i <= _e51; ++i) {
        massflux_up_half(((map_w3(1, i) + k) - 1)) = (up_flux_half(i, 1, k) * g);
        if (((k <= lcbase(i, 1)) || (lcbase(i, 1) == 0))) massflux_up_half(((map_w3(1, i) + k) - 1)) = 0.0;
      } }
    } }
  }
  for (int _i52 = 1; _i52 <= row_length; ++_i52)
    down_flux_half(_i52, 1, nlayers) = 0.0;
  { const int _e53 = n_conv_levels;
  for (k = 1; k <= _e53; ++k) {
    { const int _e54 = row_length;
    for (i = 1; i <= _e54; ++i) {
      interp = (((z_theta(i, 1, k) - z_rho(i, 1, k))) / ((z_rho(i, 1, (k + 1)) - z_rho(i, 1, k))));
      massflux_up((map_wth(1, i) + k)) = (((((1.0 - interp)) * up_flux_half(i, 1, k)) * g) + ((interp * up_flux_half(i, 1, (k + 1))) * g));
      if (((k <= lcbase(i, 1)) || (lcbase(i, 1) == 0))) massflux_up((map_wth(1, i) + k)) = 0.0;
      massflux_down((map_wth(1, i) + k)) = (((((1.0 - interp)) * down_flux_half(i, 1, k)) * g) + ((interp * down_flux_half(i, 1, (k + 1))) * g));
    } }
  } }
  if (l_pc2_homog_conv_pressure) {
    { const int _e55 = n_conv_levels;
    for (k = 1; k <= _e55; ++k) {
      { const int _e56 = row_length;
      for (i = 1; i <= _e56; ++i) {
        pressure_inc_env((map_wth(1, i) + k)) = pres_inc_env(i, 1, k);
      } }
    } }
  }
  if ((outer == outer_iterations)) {
    if ((!(entrain_up.p == nullptr))) {
      { const int _e57 = n_conv_levels;
      for (k = 1; k <= _e57; ++k) {
        { const int _e58 = row_length;
        for (i = 1; i <= _e58; ++i) {
          entrain_up((map_wth(1, i) + k)) = (ent_up(i, 1, k) * g);
          if (((k <= lcbase(i, 1)) || (lcbase(i, 1) == 0))) entrain_up((map_wth(1, i) + k)) = 0.0;
        } }
      } }
      ent_up = decltype(ent_up)();
    }
    if ((!(entrain_down.p == nullptr))) {
      { const int _e59 = n_conv_levels;
      for (k = 1; k <= _e59; ++k) {
        { const int _e60 = row_length;
        for (i = 1; i <= _e60; ++i) {
          entrain_down((map_wth(1, i) + k)) = (ent_down(i, 1, k) * g);
        } }
      } }
      ent_down = decltype(ent_down)();
    }
    if ((!(detrain_up.p == nullptr))) {
      { const int _e61 = n_conv_levels;
      for (k = 1; k <= _e61; ++k) {
        { const int _e62 = row_length;
        for (i = 1; i <= _e62; ++i) {
          detrain_up((map_wth(1, i) + k)) = (det_up(i, 1, k) * g);
          if (((k <= lcbase(i, 1)) || (lcbase(i, 1) == 0))) detrain_up((map_wth(1, i) + k)) = 0.0;
        } }
      } }
      det_up = decltype(det_up)();
    }
    if ((!(detrain_down.p == nullptr))) {
      { const int _e63 = n_conv_levels;
      for (k = 1; k <= _e63; ++k) {
        { const int _e64 = row_length;
        for (i = 1; i <= _e64; ++i) {
          detrain_down((map_wth(1, i) + k)) = (det_down(i, 1, k) * g);
        } }
      } }
      det_down = decltype(det_down)();
    }
  }
  if (l_mom) {
    { const int _e65 = n_conv_levels;
    for (k = 1; k <= _e65; ++k) {
      { const int _e66 = row_length;
      for (i = 1; i <= _e66; ++i) {
        du_conv(((map_w3(1, i) + k) - 1)) = (dubydt_p(i, 1, k) * timestep);
        dv_conv(((map_w3(1, i) + k) - 1)) = (dvbydt_p(i, 1, k) * timestep);
      } }
    } }
  }
  if (l_conv_prog_dtheta) {
    throw std::runtime_error("conv_comorph_code: lines 2693-2709 not ported (not run in the BOMEX reference)");
  }
  if (l_conv_prog_dq) {
    throw std::runtime_error("conv_comorph_code: lines 2713-2727 not ported (not run in the BOMEX reference)");
  }
  { const int _e67 = row_length;
  for (i = 1; i <= _e67; ++i) {
    { const int _e68 = n_conv_levels;
    for (k = 1; k <= _e68; ++k) {
      dcfl_conv((map_wth(1, i) + k)) = (cf_liquid_conv(i, 1, k) - cf_liq((map_wth(1, i) + k)));
      dcff_conv((map_wth(1, i) + k)) = (cf_frozen_conv(i, 1, k) - cf_ice((map_wth(1, i) + k)));
      dbcf_conv((map_wth(1, i) + k)) = (bulk_cf_conv(i, 1, k) - cf_bulk((map_wth(1, i) + k)));
    } }
    dcfl_conv((map_wth(1, i) + 0)) = dcfl_conv((map_wth(1, i) + 1));
    dcff_conv((map_wth(1, i) + 0)) = dcff_conv((map_wth(1, i) + 1));
    dbcf_conv((map_wth(1, i) + 0)) = dbcf_conv((map_wth(1, i) + 1));
  } }
  { const int _e69 = row_length;
  for (i = 1; i <= _e69; ++i) {
    dt_conv((map_wth(1, i) + 0)) = ((dt_conv((map_wth(1, i) + 1)) * exner_in_wth((map_wth(1, i) + 0))) / exner_in_wth((map_wth(1, i) + 1)));
    dmv_conv((map_wth(1, i) + 0)) = dmv_conv((map_wth(1, i) + 1));
    dmcl_conv((map_wth(1, i) + 0)) = dmcl_conv((map_wth(1, i) + 1));
    dms_conv((map_wth(1, i) + 0)) = dms_conv((map_wth(1, i) + 1));
  } }
  if ((srf_ex_cnv_gust == ip_srfexwithcnv)) {
    { const int _e70 = row_length;
    for (i = 1; i <= _e70; ++i) {
      if ((ccb(i, 1) > 0)) {
        dd_mf_cb(map_2d(1, i)) = massflux_down((map_wth(1, i) + ccb(i, 1)));
      } else {
        dd_mf_cb(map_2d(1, i)) = 0.0;
      }
    } }
  }
  { const int _e71 = n_conv_levels;
  for (k = 1; k <= _e71; ++k) {
    { const int _e72 = row_length;
    for (i = 1; i <= _e72; ++i) {
      cca((map_wth(1, i) + k)) = fmin2(cca_3d0(i, 1, k), 1.0);
      ccw((map_wth(1, i) + k)) = ccw_3d0(i, 1, k);
    } }
  } }
  if ((outer == outer_iterations)) {
    if ((!(cv_top.p == nullptr))) {
      { const int _e73 = row_length;
      for (i = 1; i <= _e73; ++i) {
        cv_top(map_2d(1, i)) = static_cast<double>(cct(i, 1));
      } }
    }
    if ((!(cv_base.p == nullptr))) {
      { const int _e74 = row_length;
      for (i = 1; i <= _e74; ++i) {
        cv_base(map_2d(1, i)) = static_cast<double>(ccb(i, 1));
      } }
    }
    if ((!(lowest_cv_top.p == nullptr))) {
      { const int _e75 = row_length;
      for (i = 1; i <= _e75; ++i) {
        lowest_cv_top(map_2d(1, i)) = static_cast<double>(lctop(i, 1));
      } }
    }
    if ((!(lowest_cv_base.p == nullptr))) {
      { const int _e76 = row_length;
      for (i = 1; i <= _e76; ++i) {
        lowest_cv_base(map_2d(1, i)) = static_cast<double>(lcbase(i, 1));
      } }
    }
    if ((!(pres_cv_top.p == nullptr))) {
      { const int _e77 = row_length;
      for (i = 1; i <= _e77; ++i) {
        if ((cct(i, 1) > 0)) {
          pres_cv_top(map_2d(1, i)) = p_rho_levels(i, 1, cct(i, 1));
        } else {
          pres_cv_top(map_2d(1, i)) = rmdi;
        }
      } }
    }
    if ((!(pres_cv_base.p == nullptr))) {
      { const int _e78 = row_length;
      for (i = 1; i <= _e78; ++i) {
        if ((ccb(i, 1) > 0)) {
          pres_cv_base(map_2d(1, i)) = p_rho_levels(i, 1, ccb(i, 1));
        } else {
          pres_cv_base(map_2d(1, i)) = rmdi;
        }
      } }
    }
    if ((!(pres_lowest_cv_top.p == nullptr))) {
      { const int _e79 = row_length;
      for (i = 1; i <= _e79; ++i) {
        if ((lctop(i, 1) > 0)) {
          pres_lowest_cv_top(map_2d(1, i)) = p_rho_levels(i, 1, lctop(i, 1));
        } else {
          pres_lowest_cv_top(map_2d(1, i)) = rmdi;
        }
      } }
    }
    if ((!(pres_lowest_cv_base.p == nullptr))) {
      { const int _e80 = row_length;
      for (i = 1; i <= _e80; ++i) {
        if ((lcbase(i, 1) > 0)) {
          pres_lowest_cv_base(map_2d(1, i)) = p_rho_levels(i, 1, lcbase(i, 1));
        } else {
          pres_lowest_cv_base(map_2d(1, i)) = rmdi;
        }
      } }
    }
    { const int _e81 = row_length;
    for (i = 1; i <= _e81; ++i) {
      { const int _e82 = bl_levels;
      for (k = 1; k <= _e82; ++k) {
        tke_bl((map_wth(1, i) + k)) = fmin2(max_tke, fmax2(tke_bl((map_wth(1, i) + k)), fipow(((massflux_up((map_wth(1, i) + k)) / (((g * rho_wet_tq(i, 1, k)) * fmin2(0.5, fmax2(0.05, cca_2d(map_2d(1, i)))))))), 2)));
      } }
    } }
  }
  if (((outer == outer_iterations) && l_tracer)) {
    throw std::runtime_error("conv_comorph_code: lines 2851-3515 not ported (not run in the BOMEX reference)");
  }
}

}  // namespace lfric::physics::cm
