// glue_conv-6a (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/glue_conv-6a.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/fortran.hpp"
#include "support/farray.hpp"
#include "support/f2c_rt.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/wtrac_conv_mod.hpp"
#include "science/physics_schemes/um/modules/cv_run_mod.hpp"
#include "science/physics_schemes/um/modules/cv_stash_flg_mod.hpp"
#include "science/physics_schemes/um/modules/cv_param_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"
#include "science/physics_schemes/um/modules/rad_input_mod.hpp"
#include "science/physics_schemes/um/modules/gen_phys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"
#include "science/physics_schemes/um/init_conv6a_mod.hpp"
#include "science/physics_schemes/um/shallow_conv_mod-6a.hpp"
#include "science/physics_schemes/um/mid_conv_mod-6a.hpp"

namespace lfric::physics {

// glue_conv_6a (glue_conv-6a.f90 lines 29-4349)
void glue_conv_6a(int ncells, int seg_size, int nlev, int n_wtrac, int nbl, int call_number, int seg_num, double* th_p, double* q_p, double* qcl_p, double* qcf_p, double* q_wtrac_p, double* qcl_wtrac_p, double* qcf_wtrac_p, double* cf_liquid_p, double* cf_frozen_p, double* bulk_cf_p, double* pstar_p, lg* bland_p, double* u_p, double* v_p, double* w_p, double* tracer_p, double* dthbydt_p, double* dqbydt_p, double* dqclbydt_p, double* dqcfbydt_p, double* dcflbydt_p, double* dcffbydt_p, double* dbcfbydt_p, double* dubydt_p, double* dvbydt_p, double* dqbydt_wtrac_p, double* dqclbydt_wtrac_p, double* dqcfbydt_wtrac_p, double* rain_p, double* snow_p, double* rain_3d_p, double* snow_3d_p, double* rain_wtrac_p, double* snow_wtrac_p, double* cca0_dp_p, double* cca0_md_p, double* cca0_sh_p, double* cca0_p, int* iccb0_p, int* icct0_p, double* cclwp0_p, double* ccw0_p, int* lcbase0_p, int* lctop_p, double* lcca_p, double* cca_p, int* iccb_p, int* icct_p, double* cclwp_p, double* ccw_p, int* lcbase_p, double* cca_2d_p, int* freeze_lev_p, double* deep_cfl_limited_p, double* mid_cfl_limited_p, lg* l_mid_all_p, int* kterm_deep_p, int* kterm_shall_p, double* precip_deep_p, double* precip_shall_p, double* precip_mid_p, double* precip_cong_p, double* wstar_dn_p, double* wstar_up_p, double* mb1_p, double* mb2_p, int* kterm_congest_p, double* uw0_p, double* vw0_p, double* w_max_p, double* zlcl_p, double* zlcl_uv_p, double* tnuc_new_p, double* tnuc_nlcl_p, double* ztop_uv_p, double* entrain_coef_p, double* conv_prog_precip_p, double* conv_prog_flx_p, double* deep_flag_p, double* past_conv_ht_p, double* cape_out_p, int n_dp, int n_cg, int n_sh, int n_md, double* r_rho_p, double* r_theta_p, double* rho_p, double* rho_theta_p, double* rho_dry_p, double* rho_dry_theta_p, double* delta_smag_p, double* exner_rho_levels_p, double* exner_layer_boundaries_p, double* exner_layer_centres_p, double* p_layer_boundaries_p, double* p_layer_centres_p, double* z_theta_p, double* z_rho_p, double timestep, double* t1_sd_p, double* q1_sd_p, int* ntml_p, int* ntpar_p, int* conv_type_p, lg* l_shallow_bl_p, lg* l_congestus_p, lg* l_mid_p, lg* cumulus_bl_p, double* wstar_p, double* wthvs_p, double* delthvu_bl_p, double* ql_ad_p, double* qsat_lcl_p, double* ftl_p, double* fqt_p, lg l_tracer, int ntra, int trlev, int n_cca_lev, lg l_calc_dxek, lg l_q_interact, double* up_flux_half_p, double* up_flux_p, double* dwn_flux_p, double* entrain_up_p, double* detrain_up_p, double* entrain_dwn_p, double* detrain_dwn_p, double* uw_deep_p, double* vw_deep_p, double* uw_shall_p, double* vw_shall_p, double* uw_mid_p, double* vw_mid_p, double* wqt_flux_sh_p, double* wthetal_flux_sh_p, double* wthetav_flux_sh_p, double* wql_flux_sh_p, double* mf_deep_p, double* mf_congest_p, double* mf_shall_p, double* mf_midlev_p, double* dt_deep_p, double* dt_congest_p, double* dt_shall_p, double* dt_midlev_p, double* dq_deep_p, double* dq_congest_p, double* dq_shall_p, double* dq_midlev_p, double* du_deep_p, double* du_congest_p, double* du_shall_p, double* du_midlev_p, double* dv_deep_p, double* dv_congest_p, double* dv_shall_p, double* dv_midlev_p, double* ind_cape_reduced_p, double* cape_ts_used_p, double* ind_deep_p, double* ind_shall_p, double* w2p_p, double* dt_dd_p, double* dq_dd_p, double* du_dd_p, double* dv_dd_p, double* area_ud_p, double* area_dd_p, void* scm_convss_dg_p, lg l_scm_convss_dg, double* g_ccp_p, double* h_ccp_p, double* ccp_strength_p) {
  using cv_run_mod::l_mom;
  using cv_run_mod::iconv_shallow;
  using cv_run_mod::iconv_congestus;
  using cv_run_mod::iconv_mid;
  using cv_run_mod::iconv_deep;
  using cv_run_mod::cca_sh_knob;
  using cv_run_mod::cca_md_knob;
  using cv_run_mod::ccw_sh_knob;
  using cv_run_mod::ccw_md_knob;
  using cv_run_mod::l_conv_hist;
  using cv_run_mod::l_conv_prog_flx;
  using cv_run_mod::l_conv_prog_precip;
  using cv_run_mod::midtrig_opt;
  using cv_stash_flg_mod::flg_up_flx;
  using cv_stash_flg_mod::flg_up_flx_half;
  using cv_stash_flg_mod::flg_dwn_flx;
  using cv_stash_flg_mod::flg_entr_up;
  using cv_stash_flg_mod::flg_entr_dwn;
  using cv_stash_flg_mod::flg_detr_up;
  using cv_stash_flg_mod::flg_detr_dwn;
  using cv_stash_flg_mod::flg_uw_shall;
  using cv_stash_flg_mod::flg_vw_shall;
  using cv_stash_flg_mod::flg_uw_mid;
  using cv_stash_flg_mod::flg_vw_mid;
  using cv_stash_flg_mod::flg_w_eqn;
  using cv_stash_flg_mod::flg_mf_shall;
  using cv_stash_flg_mod::flg_mf_midlev;
  using cv_stash_flg_mod::flg_dt_shall;
  using cv_stash_flg_mod::flg_dt_midlev;
  using cv_stash_flg_mod::flg_dq_shall;
  using cv_stash_flg_mod::flg_dq_midlev;
  using cv_stash_flg_mod::flg_du_shall;
  using cv_stash_flg_mod::flg_du_midlev;
  using cv_stash_flg_mod::flg_dv_shall;
  using cv_stash_flg_mod::flg_dv_midlev;
  using cv_stash_flg_mod::flg_area_ud;
  using cv_param_mod::mtrig_ntmlplus2;
  using cv_param_mod::mtrig_ntmlplus1;
  using cv_param_mod::mtrig_ntml;
  using cv_param_mod::mtrig_surface;
  using water_constants_mod::tm;
  using rad_input_mod::l_cca_md_prog;
  using rad_input_mod::l_cca_sh_prog;
  using wtrac_conv_mod::l_wtrac_conv;
  using gen_phys_inputs_mod::l_mr_physics;
  using mphys_inputs_mod::l_progn_tnuc;
  V2<double> th{th_p, 1, (ncells), 1};
  V2<double> q{q_p, 1, (ncells), 1};
  V2<double> qcl{qcl_p, 1, (ncells), 1};
  V2<double> qcf{qcf_p, 1, (ncells), 1};
  V3<double> q_wtrac{q_wtrac_p, 1, (ncells), 1, (nlev), 1};
  V3<double> qcl_wtrac{qcl_wtrac_p, 1, (ncells), 1, (nlev), 1};
  V3<double> qcf_wtrac{qcf_wtrac_p, 1, (ncells), 1, (nlev), 1};
  V2<double> cf_liquid{cf_liquid_p, 1, (ncells), 1};
  V2<double> cf_frozen{cf_frozen_p, 1, (ncells), 1};
  V2<double> bulk_cf{bulk_cf_p, 1, (ncells), 1};
  V1<double> pstar{pstar_p, 1};
  V1<lg> bland{bland_p, 1};
  V2<double> u{u_p, 1, (ncells), 1};
  V2<double> v{v_p, 1, (ncells), 1};
  V2<double> w{w_p, 1, (ncells), 1};
  V3<double> tracer{tracer_p, 1, (ncells), 1, (trlev), 1};
  V2<double> dthbydt{dthbydt_p, 1, (ncells), 1};
  V2<double> dqbydt{dqbydt_p, 1, (ncells), 1};
  V2<double> dqclbydt{dqclbydt_p, 1, (ncells), 1};
  V2<double> dqcfbydt{dqcfbydt_p, 1, (ncells), 1};
  V2<double> dcflbydt{dcflbydt_p, 1, (ncells), 1};
  V2<double> dcffbydt{dcffbydt_p, 1, (ncells), 1};
  V2<double> dbcfbydt{dbcfbydt_p, 1, (ncells), 1};
  V2<double> dubydt{dubydt_p, 1, (ncells), 1};
  V2<double> dvbydt{dvbydt_p, 1, (ncells), 1};
  V3<double> dqbydt_wtrac{dqbydt_wtrac_p, 1, (ncells), 1, (nlev), 1};
  V3<double> dqclbydt_wtrac{dqclbydt_wtrac_p, 1, (ncells), 1, (nlev), 1};
  V3<double> dqcfbydt_wtrac{dqcfbydt_wtrac_p, 1, (ncells), 1, (nlev), 1};
  V1<double> rain{rain_p, 1};
  V1<double> snow{snow_p, 1};
  V2<double> rain_3d{rain_3d_p, 1, (ncells), 1};
  V2<double> snow_3d{snow_3d_p, 1, (ncells), 1};
  V2<double> rain_wtrac{rain_wtrac_p, 1, (ncells), 1};
  V2<double> snow_wtrac{snow_wtrac_p, 1, (ncells), 1};
  V2<double> cca0_dp{cca0_dp_p, 1, (ncells), 1};
  V2<double> cca0_md{cca0_md_p, 1, (ncells), 1};
  V2<double> cca0_sh{cca0_sh_p, 1, (ncells), 1};
  V2<double> cca0{cca0_p, 1, (ncells), 1};
  V1<int> iccb0{iccb0_p, 1};
  V1<int> icct0{icct0_p, 1};
  V1<double> cclwp0{cclwp0_p, 1};
  V2<double> ccw0{ccw0_p, 1, (ncells), 1};
  V1<int> lcbase0{lcbase0_p, 1};
  V1<int> lctop{lctop_p, 1};
  V1<double> lcca{lcca_p, 1};
  V2<double> cca{cca_p, 1, (ncells), 1};
  V1<int> iccb{iccb_p, 1};
  V1<int> icct{icct_p, 1};
  V1<double> cclwp{cclwp_p, 1};
  V2<double> ccw{ccw_p, 1, (ncells), 1};
  V1<int> lcbase{lcbase_p, 1};
  V1<double> cca_2d{cca_2d_p, 1};
  V1<int> freeze_lev{freeze_lev_p, 1};
  V1<double> deep_cfl_limited{deep_cfl_limited_p, 1};
  V1<double> mid_cfl_limited{mid_cfl_limited_p, 1};
  V1<lg> l_mid_all{l_mid_all_p, 1};
  V1<int> kterm_deep{kterm_deep_p, 1};
  V1<int> kterm_shall{kterm_shall_p, 1};
  V1<double> precip_deep{precip_deep_p, 1};
  V1<double> precip_shall{precip_shall_p, 1};
  V1<double> precip_mid{precip_mid_p, 1};
  V1<double> precip_cong{precip_cong_p, 1};
  V1<double> wstar_dn{wstar_dn_p, 1};
  V1<double> wstar_up{wstar_up_p, 1};
  V1<double> mb1{mb1_p, 1};
  V1<double> mb2{mb2_p, 1};
  V1<int> kterm_congest{kterm_congest_p, 1};
  V1<double> uw0{uw0_p, 1};
  V1<double> vw0{vw0_p, 1};
  V1<double> w_max{w_max_p, 1};
  V1<double> zlcl{zlcl_p, 1};
  V1<double> zlcl_uv{zlcl_uv_p, 1};
  V2<double> tnuc_new{tnuc_new_p, 1, (ncells), 1};
  V1<double> tnuc_nlcl{tnuc_nlcl_p, 1};
  V1<double> ztop_uv{ztop_uv_p, 1};
  V1<double> entrain_coef{entrain_coef_p, 1};
  V2<double> conv_prog_precip{conv_prog_precip_p, 1, (ncells), 1};
  V2<double> conv_prog_flx{conv_prog_flx_p, 1, (ncells), 1};
  V1<double> deep_flag{deep_flag_p, 1};
  V1<double> past_conv_ht{past_conv_ht_p, 1};
  V1<double> cape_out{cape_out_p, 1};
  V2<double> r_rho{r_rho_p, 1, (ncells), 1};
  V2<double> r_theta{r_theta_p, 1, (ncells), 0};
  V2<double> rho{rho_p, 1, (ncells), 1};
  V2<double> rho_theta{rho_theta_p, 1, (ncells), 1};
  V2<double> rho_dry{rho_dry_p, 1, (ncells), 1};
  V2<double> rho_dry_theta{rho_dry_theta_p, 1, (ncells), 1};
  V1<double> delta_smag{delta_smag_p, 1};
  V2<double> exner_rho_levels{exner_rho_levels_p, 1, (ncells), 1};
  V2<double> exner_layer_boundaries{exner_layer_boundaries_p, 1, (ncells), 0};
  V2<double> exner_layer_centres{exner_layer_centres_p, 1, (ncells), 0};
  V2<double> p_layer_boundaries{p_layer_boundaries_p, 1, (ncells), 0};
  V2<double> p_layer_centres{p_layer_centres_p, 1, (ncells), 0};
  V2<double> z_theta{z_theta_p, 1, (ncells), 1};
  V2<double> z_rho{z_rho_p, 1, (ncells), 1};
  V1<double> t1_sd{t1_sd_p, 1};
  V1<double> q1_sd{q1_sd_p, 1};
  V1<int> ntml{ntml_p, 1};
  V1<int> ntpar{ntpar_p, 1};
  V1<int> conv_type{conv_type_p, 1};
  V1<lg> l_shallow_bl{l_shallow_bl_p, 1};
  V1<lg> l_congestus{l_congestus_p, 1};
  V1<lg> l_mid{l_mid_p, 1};
  V1<lg> cumulus_bl{cumulus_bl_p, 1};
  V1<double> wstar{wstar_p, 1};
  V1<double> wthvs{wthvs_p, 1};
  V1<double> delthvu_bl{delthvu_bl_p, 1};
  V1<double> ql_ad{ql_ad_p, 1};
  V1<double> qsat_lcl{qsat_lcl_p, 1};
  V1<double> ftl{ftl_p, 1};
  V1<double> fqt{fqt_p, 1};
  V2<double> up_flux_half{up_flux_half_p, 1, (ncells), 1};
  V2<double> up_flux{up_flux_p, 1, (ncells), 1};
  V2<double> dwn_flux{dwn_flux_p, 1, (ncells), 1};
  V2<double> entrain_up{entrain_up_p, 1, (ncells), 1};
  V2<double> detrain_up{detrain_up_p, 1, (ncells), 1};
  V2<double> entrain_dwn{entrain_dwn_p, 1, (ncells), 1};
  V2<double> detrain_dwn{detrain_dwn_p, 1, (ncells), 1};
  V2<double> uw_deep{uw_deep_p, 1, (ncells), 1};
  V2<double> vw_deep{vw_deep_p, 1, (ncells), 1};
  V2<double> uw_shall{uw_shall_p, 1, (ncells), 1};
  V2<double> vw_shall{vw_shall_p, 1, (ncells), 1};
  V2<double> uw_mid{uw_mid_p, 1, (ncells), 1};
  V2<double> vw_mid{vw_mid_p, 1, (ncells), 1};
  V2<double> wqt_flux_sh{wqt_flux_sh_p, 1, (ncells), 1};
  V2<double> wthetal_flux_sh{wthetal_flux_sh_p, 1, (ncells), 1};
  V2<double> wthetav_flux_sh{wthetav_flux_sh_p, 1, (ncells), 1};
  V2<double> wql_flux_sh{wql_flux_sh_p, 1, (ncells), 1};
  V2<double> mf_deep{mf_deep_p, 1, (ncells), 1};
  V2<double> mf_congest{mf_congest_p, 1, (ncells), 1};
  V2<double> mf_shall{mf_shall_p, 1, (ncells), 1};
  V2<double> mf_midlev{mf_midlev_p, 1, (ncells), 1};
  V2<double> dt_deep{dt_deep_p, 1, (ncells), 1};
  V2<double> dt_congest{dt_congest_p, 1, (ncells), 1};
  V2<double> dt_shall{dt_shall_p, 1, (ncells), 1};
  V2<double> dt_midlev{dt_midlev_p, 1, (ncells), 1};
  V2<double> dq_deep{dq_deep_p, 1, (ncells), 1};
  V2<double> dq_congest{dq_congest_p, 1, (ncells), 1};
  V2<double> dq_shall{dq_shall_p, 1, (ncells), 1};
  V2<double> dq_midlev{dq_midlev_p, 1, (ncells), 1};
  V2<double> du_deep{du_deep_p, 1, (ncells), 1};
  V2<double> du_congest{du_congest_p, 1, (ncells), 1};
  V2<double> du_shall{du_shall_p, 1, (ncells), 1};
  V2<double> du_midlev{du_midlev_p, 1, (ncells), 1};
  V2<double> dv_deep{dv_deep_p, 1, (ncells), 1};
  V2<double> dv_congest{dv_congest_p, 1, (ncells), 1};
  V2<double> dv_shall{dv_shall_p, 1, (ncells), 1};
  V2<double> dv_midlev{dv_midlev_p, 1, (ncells), 1};
  V1<double> ind_cape_reduced{ind_cape_reduced_p, 1};
  V1<double> cape_ts_used{cape_ts_used_p, 1};
  V1<double> ind_deep{ind_deep_p, 1};
  V1<double> ind_shall{ind_shall_p, 1};
  V2<double> w2p{w2p_p, 1, (ncells), 1};
  V2<double> dt_dd{dt_dd_p, 1, (ncells), 1};
  V2<double> dq_dd{dq_dd_p, 1, (ncells), 1};
  V2<double> du_dd{du_dd_p, 1, (ncells), 1};
  V2<double> dv_dd{dv_dd_p, 1, (ncells), 1};
  V2<double> area_ud{area_ud_p, 1, (ncells), 1};
  V2<double> area_dd{area_dd_p, 1, (ncells), 1};
  V1<double> g_ccp{g_ccp_p, 1};
  V1<double> h_ccp{h_ccp_p, 1};
  V1<double> ccp_strength{ccp_strength_p, 1};
  const double deep_depth = 2500.0;
  const double safety_margin = 1.0e-100;
  const std::string routinename = "GLUE_CONV_6A";
  const int zhook_in = 0;
  const int zhook_out = 1;
  [[maybe_unused]] A3<double> dtrabydt(1, seg_size, 1, nlev, 1, ntra);
  [[maybe_unused]] int error_point = uninit_value<int>();
  [[maybe_unused]] A1<int> dpi(1, n_dp);
  [[maybe_unused]] A1<int> ntml_dp(1, n_dp);
  [[maybe_unused]] A1<int> ntpar_dp(1, n_dp);
  [[maybe_unused]] A1<double> pstar_dp(1, n_dp);
  [[maybe_unused]] A1<double> recip_pstar_dp(1, n_dp);
  [[maybe_unused]] A1<double> t1_sd_dp(1, n_dp);
  [[maybe_unused]] A1<double> q1_sd_dp(1, n_dp);
  [[maybe_unused]] A1<double> uw0_dp(1, n_dp);
  [[maybe_unused]] A1<double> vw0_dp(1, n_dp);
  [[maybe_unused]] A1<double> zlcl_uv_dp(1, n_dp);
  [[maybe_unused]] A1<double> tnuc_nlcl_dp(1, n_dp);
  [[maybe_unused]] A1<double> wstar_dp(1, n_dp);
  [[maybe_unused]] A1<double> delthvu_dp(1, n_dp);
  [[maybe_unused]] A1<double> entrain_coef_dp(1, n_dp);
  [[maybe_unused]] A1<double> qsat_lcl_dp(1, n_dp);
  [[maybe_unused]] A1<double> ccp_strength_dp(1, n_dp);
  [[maybe_unused]] A1<double> g_ccp_dp(1, n_dp);
  [[maybe_unused]] A1<double> h_ccp_dp(1, n_dp);
  [[maybe_unused]] A2<double> p_layer_centres_dp(1, n_dp, 0, nlev);
  [[maybe_unused]] A2<double> p_layer_boundaries_dp(1, n_dp, 0, nlev);
  [[maybe_unused]] A2<double> exner_rho_levels_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A2<double> exner_layer_centres_dp(1, n_dp, 0, nlev);
  [[maybe_unused]] A2<double> exner_layer_boundaries_dp(1, n_dp, 0, nlev);
  [[maybe_unused]] A2<double> r2rho_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A2<double> r2rho_th_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A2<double> rho_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A2<double> rho_theta_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A2<double> dr_across_th_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A2<double> dr_across_rh_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A2<double> z_theta_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A2<double> z_rho_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A2<double> r_rho_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A2<double> r_theta_dp(1, n_dp, 0, nlev);
  [[maybe_unused]] A2<double> conv_prog_precip_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A2<double> conv_prog_flx_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A1<lg> bland_dp(1, n_dp);
  [[maybe_unused]] A2<double> u_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A2<double> v_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A2<double> w_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A2<double> th_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A2<double> q_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A2<double> qse_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A3<double> tracer_dp(1, n_dp, 1, trlev, 1, ntra);
  [[maybe_unused]] A2<double> dthbydt_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A2<double> dqbydt_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A2<double> dubydt_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A2<double> dvbydt_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A1<double> rain_dp(1, n_dp);
  [[maybe_unused]] A1<double> snow_dp(1, n_dp);
  [[maybe_unused]] A2<double> rain_3d_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A2<double> snow_3d_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A1<double> tcw_dp(1, n_dp);
  [[maybe_unused]] A1<double> cclwp_dp(1, n_dp);
  [[maybe_unused]] A1<double> lcca_dp(1, n_dp);
  [[maybe_unused]] A1<double> cape_out_dp(1, n_dp);
  [[maybe_unused]] A1<double> mb_dp(1, n_dp);
  [[maybe_unused]] A1<int> iccb_dp(1, n_dp);
  [[maybe_unused]] A1<int> icct_dp(1, n_dp);
  [[maybe_unused]] A1<int> lcbase_dp(1, n_dp);
  [[maybe_unused]] A1<int> lctop_dp(1, n_dp);
  [[maybe_unused]] A1<int> freeze_lev_dp(1, n_dp);
  [[maybe_unused]] A2<double> ccw_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A2<double> up_flux_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A2<double> up_flux_half_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A2<double> dwn_flux_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A2<double> entrain_up_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A2<double> detrain_up_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A2<double> entrain_dwn_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A2<double> detrain_dwn_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A2<double> uw_deep_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A2<double> vw_deep_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A1<double> w_max_dp(1, n_dp);
  [[maybe_unused]] A2<double> qcl_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A2<double> qcf_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A2<double> cf_liquid_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A2<double> cf_frozen_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A2<double> dqclbydt_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A2<double> dqcfbydt_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A2<double> dcflbydt_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A2<double> dcffbydt_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A2<double> dbcfbydt_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A3<double> dtrabydt_dp(1, n_dp, 1, nlev, 1, ntra);
  [[maybe_unused]] A1<int> kterm_dp(1, n_dp);
  [[maybe_unused]] A1<double> cca_2d_dp(1, n_dp);
  [[maybe_unused]] A2<double> cca_dp(1, n_dp, 1, n_cca_lev);
  [[maybe_unused]] A1<double> ind_cape_reduced_dp(1, n_dp);
  [[maybe_unused]] A1<double> cape_ts_used_dp(1, n_dp);
  [[maybe_unused]] A1<double> cfl_limited_dp(1, n_dp);
  [[maybe_unused]] A1<double> ind_deep_dp(1, n_dp);
  [[maybe_unused]] A2<double> dt_dd_temp;
  [[maybe_unused]] A2<double> dq_dd_temp;
  [[maybe_unused]] A2<double> area_ud_temp;
  [[maybe_unused]] A2<double> rho_dry_temp;
  [[maybe_unused]] A2<double> rho_dry_theta_temp;
  [[maybe_unused]] A1<int> cgi(1, n_cg);
  [[maybe_unused]] A1<int> ntml_cg(1, n_cg);
  [[maybe_unused]] A1<int> ntpar_cg(1, n_cg);
  [[maybe_unused]] A1<double> pstar_cg(1, n_cg);
  [[maybe_unused]] A1<double> recip_pstar_cg(1, n_cg);
  [[maybe_unused]] A1<double> delthvu_cg(1, n_cg);
  [[maybe_unused]] A1<double> uw0_cg(1, n_cg);
  [[maybe_unused]] A1<double> vw0_cg(1, n_cg);
  [[maybe_unused]] A1<double> wstar_cg(1, n_cg);
  [[maybe_unused]] A1<double> wthvs_cg(1, n_cg);
  [[maybe_unused]] A1<double> zlcl_uv_cg(1, n_cg);
  [[maybe_unused]] A1<double> tnuc_nlcl_cg(1, n_cg);
  [[maybe_unused]] A1<double> ztop_uv_cg(1, n_cg);
  [[maybe_unused]] A1<double> entrain_coef_cg(1, n_cg);
  [[maybe_unused]] A1<double> ccp_strength_cg(1, n_cg);
  [[maybe_unused]] A2<double> p_layer_centres_cg(1, n_cg, 0, nlev);
  [[maybe_unused]] A2<double> p_layer_boundaries_cg(1, n_cg, 0, nlev);
  [[maybe_unused]] A2<double> exner_rho_levels_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A2<double> exner_layer_centres_cg(1, n_cg, 0, nlev);
  [[maybe_unused]] A2<double> exner_layer_boundaries_cg(1, n_cg, 0, nlev);
  [[maybe_unused]] A2<double> z_theta_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A2<double> z_rho_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A2<double> u_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A2<double> v_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A2<double> th_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A2<double> q_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A2<double> ccw_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A2<double> qse_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A2<double> r_rho_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A2<double> r_theta_cg(1, n_cg, 0, nlev);
  [[maybe_unused]] A2<double> r2rho_th_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A2<double> r2rho_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A2<double> dr_across_th_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A2<double> dr_across_rh_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A2<double> rho_theta_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A2<double> conv_prog_precip_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A2<double> conv_prog_flx_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A1<lg> bland_cg(1, n_cg);
  [[maybe_unused]] A3<double> tracer_cg(1, n_cg, 1, trlev, 1, ntra);
  [[maybe_unused]] A3<double> dtrabydt_cg(1, n_cg, 1, nlev, 1, ntra);
  [[maybe_unused]] A2<double> dthbydt_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A2<double> dqbydt_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A2<double> dubydt_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A2<double> dvbydt_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A1<double> rain_cg(1, n_cg);
  [[maybe_unused]] A1<double> snow_cg(1, n_cg);
  [[maybe_unused]] A2<double> rain_3d_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A2<double> snow_3d_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A1<double> tcw_cg(1, n_cg);
  [[maybe_unused]] A1<double> cclwp_cg(1, n_cg);
  [[maybe_unused]] A1<double> lcca_cg(1, n_cg);
  [[maybe_unused]] A1<double> cape_out_cg(1, n_cg);
  [[maybe_unused]] A1<double> cca_2d_cg(1, n_cg);
  [[maybe_unused]] A2<double> cca_cg(1, n_cg, 1, n_cca_lev);
  [[maybe_unused]] A1<int> iccb_cg(1, n_cg);
  [[maybe_unused]] A1<int> icct_cg(1, n_cg);
  [[maybe_unused]] A1<int> lcbase_cg(1, n_cg);
  [[maybe_unused]] A1<int> lctop_cg(1, n_cg);
  [[maybe_unused]] A1<int> freeze_lev_cg(1, n_cg);
  [[maybe_unused]] A1<int> kterm_cg(1, n_cg);
  [[maybe_unused]] A2<double> up_flux_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A2<double> up_flux_half_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A2<double> dwn_flux_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A2<double> entrain_up_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A2<double> detrain_up_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A2<double> entrain_dwn_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A2<double> detrain_dwn_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A2<double> uw_shall_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A2<double> vw_shall_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A2<double> qcl_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A2<double> qcf_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A2<double> cf_liquid_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A2<double> cf_frozen_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A2<double> bulk_cf_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A2<double> dqclbydt_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A2<double> dqcfbydt_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A2<double> dcflbydt_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A2<double> dcffbydt_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A2<double> dbcfbydt_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A1<int> shi(1, n_sh);
  [[maybe_unused]] A1<int> ntml_sh(1, n_sh);
  [[maybe_unused]] A1<int> ntpar_sh(1, n_sh);
  [[maybe_unused]] A1<int> kterm_sh(1, n_sh);
  [[maybe_unused]] A1<int> conv_type_sh(1, n_sh);
  [[maybe_unused]] A1<double> pstar_sh(1, n_sh);
  [[maybe_unused]] A1<double> recip_pstar_sh(1, n_sh);
  [[maybe_unused]] A1<double> delthvu_sh(1, n_sh);
  [[maybe_unused]] A1<double> ql_ad_sh(1, n_sh);
  [[maybe_unused]] A1<double> uw0_sh(1, n_sh);
  [[maybe_unused]] A1<double> vw0_sh(1, n_sh);
  [[maybe_unused]] A1<double> wstar_sh(1, n_sh);
  [[maybe_unused]] A1<double> wthvs_sh(1, n_sh);
  [[maybe_unused]] A1<double> zlcl_sh(1, n_sh);
  [[maybe_unused]] A1<double> zlcl_uv_sh(1, n_sh);
  [[maybe_unused]] A1<double> tnuc_nlcl_sh(1, n_sh);
  [[maybe_unused]] A1<double> ztop_uv_sh(1, n_sh);
  [[maybe_unused]] A1<double> entrain_coef_sh(1, n_sh);
  [[maybe_unused]] A1<double> delta_smag_sh(1, n_sh);
  [[maybe_unused]] A1<double> ind_shall_sh(1, n_sh);
  [[maybe_unused]] A1<double> ccp_strength_sh(1, n_sh);
  [[maybe_unused]] A2<double> p_layer_centres_sh(1, n_sh, 0, nlev);
  [[maybe_unused]] A2<double> p_layer_boundaries_sh(1, n_sh, 0, nlev);
  [[maybe_unused]] A2<double> exner_rho_levels_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> exner_layer_centres_sh(1, n_sh, 0, nlev);
  [[maybe_unused]] A2<double> exner_layer_boundaries_sh(1, n_sh, 0, nlev);
  [[maybe_unused]] A2<double> z_theta_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> z_rho_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> rho_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> r_rho_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> r_theta_sh(1, n_sh, 0, nlev);
  [[maybe_unused]] A2<double> r2rho_th_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> r2rho_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> dr_across_th_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> dr_across_rh_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> rho_theta_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> conv_prog_precip_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> conv_prog_flx_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A1<lg> bland_sh(1, n_sh);
  [[maybe_unused]] A2<double> u_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> v_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> w_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> th_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> q_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> qse_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> dthbydt_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> dqbydt_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> dubydt_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> dvbydt_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A1<double> rain_sh(1, n_sh);
  [[maybe_unused]] A1<double> snow_sh(1, n_sh);
  [[maybe_unused]] A2<double> rain_3d_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> snow_3d_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A1<double> tcw_sh(1, n_sh);
  [[maybe_unused]] A1<double> cclwp_sh(1, n_sh);
  [[maybe_unused]] A1<double> lcca_sh(1, n_sh);
  [[maybe_unused]] A1<double> cape_out_sh(1, n_sh);
  [[maybe_unused]] A1<double> cca_2d_sh(1, n_sh);
  [[maybe_unused]] A2<double> cca_sh(1, n_sh, 1, n_cca_lev);
  [[maybe_unused]] A1<double> wstar_up_sh(1, n_sh);
  [[maybe_unused]] A1<double> mb1_sh(1, n_sh);
  [[maybe_unused]] A1<double> mb2_sh(1, n_sh);
  [[maybe_unused]] A1<int> iccb_sh(1, n_sh);
  [[maybe_unused]] A1<int> icct_sh(1, n_sh);
  [[maybe_unused]] A1<int> lcbase_sh(1, n_sh);
  [[maybe_unused]] A1<int> lctop_sh(1, n_sh);
  [[maybe_unused]] A1<int> freeze_lev_sh(1, n_sh);
  [[maybe_unused]] A2<double> ccw_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> up_flux_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> up_flux_half_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> dwn_flux_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> entrain_up_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> detrain_up_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> entrain_dwn_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> detrain_dwn_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> uw_shall_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> vw_shall_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> qcl_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> qcf_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> cf_liquid_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> cf_frozen_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> dqclbydt_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> dqcfbydt_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> dcflbydt_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> dcffbydt_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> dbcfbydt_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A3<double> tracer_sh(1, n_sh, 1, trlev, 1, ntra);
  [[maybe_unused]] A3<double> dtrabydt_sh(1, n_sh, 1, nlev, 1, ntra);
  [[maybe_unused]] A2<double> w2p_sh(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> w2p_cg(1, n_cg, 1, nlev);
  [[maybe_unused]] A2<double> w2p_md(1, n_md, 1, nlev);
  [[maybe_unused]] A2<double> w2p_dp(1, n_dp, 1, nlev);
  [[maybe_unused]] A1<int> midtrig(1, n_md);
  [[maybe_unused]] A1<int> mdi(1, n_md);
  [[maybe_unused]] A1<int> ntml_md(1, n_md);
  [[maybe_unused]] A1<int> ntpar_md(1, n_md);
  [[maybe_unused]] A1<double> pstar_md(1, n_md);
  [[maybe_unused]] A1<double> recip_pstar_md(1, n_md);
  [[maybe_unused]] A1<double> ccp_strength_md(1, n_md);
  [[maybe_unused]] A1<double> g_ccp_md(1, n_md);
  [[maybe_unused]] A1<double> h_ccp_md(1, n_md);
  [[maybe_unused]] A1<lg> bland_md(1, n_md);
  [[maybe_unused]] A1<lg> l_mid_md(1, n_md);
  [[maybe_unused]] A1<double> ftl_md(1, n_md);
  [[maybe_unused]] A1<double> fqt_md(1, n_md);
  [[maybe_unused]] A1<double> cca_2d_md(1, n_md);
  [[maybe_unused]] A2<double> cca_md(1, n_md, 1, n_cca_lev);
  [[maybe_unused]] A2<double> p_layer_centres_md(1, n_md, 0, nlev);
  [[maybe_unused]] A2<double> p_layer_boundaries_md(1, n_md, 0, nlev);
  [[maybe_unused]] A2<double> exner_rho_levels_md(1, n_md, 1, nlev);
  [[maybe_unused]] A2<double> exner_layer_centres_md(1, n_md, 0, nlev);
  [[maybe_unused]] A2<double> exner_layer_boundaries_md(1, n_md, 0, nlev);
  [[maybe_unused]] A2<double> z_theta_md(1, n_md, 1, nlev);
  [[maybe_unused]] A2<double> z_rho_md(1, n_md, 1, nlev);
  [[maybe_unused]] A2<double> r_theta_md(1, n_md, 0, nlev);
  [[maybe_unused]] A2<double> r_rho_md(1, n_md, 1, nlev);
  [[maybe_unused]] A2<double> r2rho_th_md(1, n_md, 1, nlev);
  [[maybe_unused]] A2<double> r2rho_md(1, n_md, 1, nlev);
  [[maybe_unused]] A2<double> rho_md(1, n_md, 1, nlev);
  [[maybe_unused]] A2<double> rho_theta_md(1, n_md, 1, nlev);
  [[maybe_unused]] A2<double> dr_across_th_md(1, n_md, 1, nlev);
  [[maybe_unused]] A2<double> dr_across_rh_md(1, n_md, 1, nlev);
  [[maybe_unused]] A2<double> u_md(1, n_md, 1, nlev);
  [[maybe_unused]] A2<double> v_md(1, n_md, 1, nlev);
  [[maybe_unused]] A2<double> w_md(1, n_md, 1, nlev);
  [[maybe_unused]] A2<double> th_md(1, n_md, 1, nlev);
  [[maybe_unused]] A2<double> q_md(1, n_md, 1, nlev);
  [[maybe_unused]] A2<double> conv_prog_precip_md(1, n_md, 1, nlev);
  [[maybe_unused]] A2<double> conv_prog_flx_md(1, n_md, 1, nlev);
  [[maybe_unused]] A2<double> dthbydt_md(1, n_md, 1, nlev);
  [[maybe_unused]] A2<double> dqbydt_md(1, n_md, 1, nlev);
  [[maybe_unused]] A2<double> dubydt_md(1, n_md, 1, nlev);
  [[maybe_unused]] A2<double> dvbydt_md(1, n_md, 1, nlev);
  [[maybe_unused]] A1<double> rain_md(1, n_md);
  [[maybe_unused]] A1<double> snow_md(1, n_md);
  [[maybe_unused]] A2<double> rain_3d_md(1, n_md, 1, nlev);
  [[maybe_unused]] A2<double> snow_3d_md(1, n_md, 1, nlev);
  [[maybe_unused]] A2<double> uw_mid_md(1, n_md, 1, nlev);
  [[maybe_unused]] A2<double> vw_mid_md(1, n_md, 1, nlev);
  [[maybe_unused]] A1<double> cclwp_md(1, n_md);
  [[maybe_unused]] A2<double> ccw_md(1, n_md, 1, nlev);
  [[maybe_unused]] A1<double> lcca_md(1, n_md);
  [[maybe_unused]] A1<double> cape_out_md(1, n_md);
  [[maybe_unused]] A1<double> cfl_limited_md(1, n_md);
  [[maybe_unused]] A1<int> iccb_md(1, n_md);
  [[maybe_unused]] A1<int> icct_md(1, n_md);
  [[maybe_unused]] A1<int> lcbase_md(1, n_md);
  [[maybe_unused]] A1<int> lctop_md(1, n_md);
  [[maybe_unused]] A1<int> freeze_lev_md(1, n_md);
  [[maybe_unused]] A2<double> up_flux_md(1, n_md, 1, nlev);
  [[maybe_unused]] A2<double> up_flux_half_md(1, n_md, 1, nlev);
  [[maybe_unused]] A2<double> dwn_flux_md(1, n_md, 1, nlev);
  [[maybe_unused]] A2<double> entrain_up_md(1, n_md, 1, nlev);
  [[maybe_unused]] A2<double> detrain_up_md(1, n_md, 1, nlev);
  [[maybe_unused]] A2<double> entrain_dwn_md(1, n_md, 1, nlev);
  [[maybe_unused]] A2<double> detrain_dwn_md(1, n_md, 1, nlev);
  [[maybe_unused]] A1<double> w_max_md(1, n_md);
  [[maybe_unused]] A2<double> qcl_md(1, n_md, 1, nlev);
  [[maybe_unused]] A2<double> qcf_md(1, n_md, 1, nlev);
  [[maybe_unused]] A2<double> cf_liquid_md(1, n_md, 1, nlev);
  [[maybe_unused]] A2<double> cf_frozen_md(1, n_md, 1, nlev);
  [[maybe_unused]] A2<double> qse_md(1, n_md, 1, nlev);
  [[maybe_unused]] A2<double> dqclbydt_md(1, n_md, 1, nlev);
  [[maybe_unused]] A2<double> dqcfbydt_md(1, n_md, 1, nlev);
  [[maybe_unused]] A2<double> dcflbydt_md(1, n_md, 1, nlev);
  [[maybe_unused]] A2<double> dcffbydt_md(1, n_md, 1, nlev);
  [[maybe_unused]] A2<double> dbcfbydt_md(1, n_md, 1, nlev);
  [[maybe_unused]] A3<double> tracer_md(1, n_md, 1, trlev, 1, ntra);
  [[maybe_unused]] A3<double> dtrabydt_md(1, n_md, 1, nlev, 1, ntra);
  [[maybe_unused]] A2<double> tnuc_new_md(1, n_md, 1, nlev);
  [[maybe_unused]] int errorstatus = uninit_value<int>();
  [[maybe_unused]] lg l_deep = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] double decay_amount = uninit_value<double>();
  [[maybe_unused]] double cld_depth = uninit_value<double>();
  [[maybe_unused]] A2<double> mt(1, seg_size, 1, nlev);
  [[maybe_unused]] double denom = uninit_value<double>();
  [[maybe_unused]] A2<double> qse_mix(1, seg_size, 1, nlev);
  [[maybe_unused]] A1<double> recip_pstar(1, seg_size);
  [[maybe_unused]] A2<double> qse(1, seg_size, 1, nlev);
  [[maybe_unused]] A1<double> pt(1, seg_size);
  [[maybe_unused]] A1<double> tt(1, seg_size);
  [[maybe_unused]] A1<double> ttkm1(1, seg_size);
  [[maybe_unused]] A2<double> r2rho_th(1, seg_size, 1, nlev);
  [[maybe_unused]] A2<double> r2rho(1, seg_size, 1, nlev);
  [[maybe_unused]] A2<double> dr_across_th(1, seg_size, 1, nlev);
  [[maybe_unused]] A2<double> dr_across_rh(1, seg_size, 1, nlev);
  [[maybe_unused]] A1<int> index1(1, seg_size);
  [[maybe_unused]] int nconv_all = uninit_value<int>();
  [[maybe_unused]] A1<double> limited_step(1, seg_size);
  [[maybe_unused]] A1<double> step_test(1, seg_size);
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int ktra = uninit_value<int>();
  [[maybe_unused]] int i_wt = uninit_value<int>();
  [[maybe_unused]] int ierror = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  init_6a_rain(seg_size, nlev, n_sh, n_dp, n_cg, n_md, ptr(rain_3d_sh), ptr(snow_3d_sh), ptr(rain_3d_dp), ptr(snow_3d_dp), ptr(rain_3d_cg), ptr(snow_3d_cg), ptr(rain_3d_md), ptr(snow_3d_md), ptr(ind_cape_reduced), ptr(cape_ts_used), ptr(ind_deep), ptr(ind_shall), ptr(kterm_deep), ptr(kterm_shall), ptr(kterm_congest));
  if (flg_w_eqn) {
    init_6a_w2p(nlev, n_sh, n_dp, n_cg, n_md, ptr(w2p_sh), ptr(w2p_cg), ptr(w2p_md), ptr(w2p_dp));
  }
  init_6a_npnts(seg_size, nlev, n_cca_lev, ncells, n_wtrac, ptr(dqbydt), ptr(dthbydt), ptr(dqclbydt), ptr(dqcfbydt), ptr(dcflbydt), ptr(dcffbydt), ptr(dbcfbydt), ptr(dqbydt_wtrac), ptr(dqclbydt_wtrac), ptr(dqcfbydt_wtrac), ptr(ccw), ptr(cca), ptr(dt_dd), ptr(dq_dd), ptr(du_dd), ptr(dv_dd), ptr(area_ud), ptr(area_dd), ptr(up_flux), ptr(up_flux_half), ptr(dwn_flux), ptr(entrain_up), ptr(detrain_up), ptr(entrain_dwn), ptr(detrain_dwn), ptr(mf_deep), ptr(mf_congest), ptr(mf_shall), ptr(mf_midlev), ptr(dt_deep), ptr(dt_congest), ptr(dt_shall), ptr(dt_midlev), ptr(dq_deep), ptr(dq_congest), ptr(dq_shall), ptr(dq_midlev), ptr(du_deep), ptr(du_congest), ptr(du_shall), ptr(du_midlev), ptr(dv_deep), ptr(dv_congest), ptr(dv_shall), ptr(dv_midlev), ptr(wqt_flux_sh), ptr(wql_flux_sh), ptr(wthetal_flux_sh), ptr(wthetav_flux_sh), ptr(uw_deep), ptr(vw_deep), ptr(uw_shall), ptr(vw_shall), ptr(uw_mid), ptr(vw_mid));
  init_6a_moist(seg_size, nlev, ncells, ntra, ptr(rho_theta), ptr(rho_dry_theta), ptr(mt), ptr(dubydt), ptr(dvbydt), ptr(dtrabydt), l_tracer);
  { const int _e1 = nlev;
  for (k = 1; k <= _e1; ++k) {
    { const int _e2 = seg_size;
    for (i = 1; i <= _e2; ++i) {
      dr_across_rh(i, k) = (r_theta(i, k) - r_theta(i, (k - 1)));
      r2rho(i, k) = ((r_rho(i, k) * r_rho(i, k)) * rho(i, k));
    } }
  } }
  k = 1;
  { const int _e3 = seg_size;
  for (i = 1; i <= _e3; ++i) {
    dr_across_th(i, k) = (r_rho(i, (k + 1)) - r_theta(i, 0));
    r2rho_th(i, k) = ((r_theta(i, k) * r_theta(i, k)) * rho_theta(i, k));
  } }
  { const int _e4 = (nlev - 1);
  for (k = 2; k <= _e4; ++k) {
    { const int _e5 = seg_size;
    for (i = 1; i <= _e5; ++i) {
      dr_across_th(i, k) = (r_rho(i, (k + 1)) - r_rho(i, k));
      r2rho_th(i, k) = ((r_theta(i, k) * r_theta(i, k)) * rho_theta(i, k));
    } }
  } }
  k = nlev;
  { const int _e6 = seg_size;
  for (i = 1; i <= _e6; ++i) {
    dr_across_th(i, k) = (r_theta(i, nlev) - r_rho(i, k));
    r2rho_th(i, k) = ((r_theta(i, k) * r_theta(i, k)) * rho_theta(i, (k - 1)));
  } }
  { const int _e7 = seg_size;
  for (i = 1; i <= _e7; ++i) {
    recip_pstar(i) = (1.0 / pstar(i));
    freeze_lev(i) = 1;
  } }
  { const int _e8 = nlev;
  for (k = 1; k <= _e8; ++k) {
    if ((k == 1)) {
      { const int _e9 = seg_size;
      for (i = 1; i <= _e9; ++i) {
        tt(i) = (th(i, k) * exner_layer_centres(i, k));
        pt(i) = p_layer_centres(i, k);
      } }
    } else {
      { const int _e10 = seg_size;
      for (i = 1; i <= _e10; ++i) {
        ttkm1(i) = tt(i);
        tt(i) = (th(i, k) * exner_layer_centres(i, k));
        pt(i) = p_layer_centres(i, k);
        if (((tt(i) < tm) && (ttkm1(i) >= tm))) {
          if ((freeze_lev(i) == 1)) {
            freeze_lev(i) = k;
          }
        }
      } }
    }
    qsat(&qse(1, k), ptr(tt), ptr(pt), seg_size);
    if (((iconv_deep == 2) || ((iconv_shallow >= 2)))) {
      throw std::runtime_error("glue_conv_6a: lines 1491-1491 not ported (not run in the BOMEX reference)");
    }
  } }
  if ((std::max<int>(std::max<int>(n_dp, n_sh), n_md) > 0)) {
  }
  if (((n_dp > 0) && (iconv_deep > 0))) {
    throw std::runtime_error("glue_conv_6a: lines 1522-2205 not ported (not run in the BOMEX reference)");
  }
  if (l_conv_hist) {
    throw std::runtime_error("glue_conv_6a: lines 2216-2230 not ported (not run in the BOMEX reference)");
  }
  if (((n_sh > 0) && (iconv_shallow > 0))) {
    rho_dry_temp = A2<double>(1, n_sh, 1, nlev);
    rho_dry_theta_temp = A2<double>(1, n_sh, 1, nlev);
    j = 0;
    { const int _e11 = seg_size;
    for (i = 1; i <= _e11; ++i) {
      if ((cumulus_bl(i) && l_shallow_bl(i))) {
        j = (j + 1);
        shi(j) = i;
      }
    } }
    { const int _e12 = n_sh;
    for (j = 1; j <= _e12; ++j) {
      bland_sh(j) = bland(shi(j));
      delthvu_sh(j) = delthvu_bl(shi(j));
      ql_ad_sh(j) = ql_ad(shi(j));
      ntml_sh(j) = ntml(shi(j));
      ntpar_sh(j) = ntpar(shi(j));
      conv_type_sh(j) = conv_type(shi(j));
      pstar_sh(j) = pstar(shi(j));
      recip_pstar_sh(j) = recip_pstar(shi(j));
      uw0_sh(j) = uw0(shi(j));
      vw0_sh(j) = vw0(shi(j));
      wstar_sh(j) = wstar(shi(j));
      wthvs_sh(j) = wthvs(shi(j));
      zlcl_uv_sh(j) = zlcl_uv(shi(j));
      ztop_uv_sh(j) = ztop_uv(shi(j));
      freeze_lev_sh(j) = freeze_lev(shi(j));
      entrain_coef_sh(j) = entrain_coef(shi(j));
      delta_smag_sh(j) = delta_smag(shi(j));
      ccp_strength_sh(j) = ccp_strength(shi(j));
      wstar_up_sh(j) = 0.0;
      mb1_sh(j) = 0.0;
      mb2_sh(j) = 0.0;
    } }
    { const int _e13 = nlev;
    for (k = 0; k <= _e13; ++k) {
      { const int _e14 = n_sh;
      for (j = 1; j <= _e14; ++j) {
        p_layer_centres_sh(j, k) = p_layer_centres(shi(j), k);
        p_layer_boundaries_sh(j, k) = p_layer_boundaries(shi(j), k);
        exner_layer_centres_sh(j, k) = exner_layer_centres(shi(j), k);
        exner_layer_boundaries_sh(j, k) = exner_layer_boundaries(shi(j), k);
        r_theta_sh(j, k) = r_theta(shi(j), k);
      } }
    } }
    { const int _e15 = nlev;
    for (k = 1; k <= _e15; ++k) {
      { const int _e16 = n_sh;
      for (j = 1; j <= _e16; ++j) {
        u_sh(j, k) = u(shi(j), k);
        v_sh(j, k) = v(shi(j), k);
        w_sh(j, k) = w(shi(j), k);
        th_sh(j, k) = th(shi(j), k);
        exner_rho_levels_sh(j, k) = exner_rho_levels(shi(j), k);
        z_theta_sh(j, k) = z_theta(shi(j), k);
        z_rho_sh(j, k) = z_rho(shi(j), k);
        rho_sh(j, k) = rho(shi(j), k);
        rho_theta_sh(j, k) = rho_theta(shi(j), k);
        r2rho_sh(j, k) = r2rho(shi(j), k);
        r2rho_th_sh(j, k) = r2rho_th(shi(j), k);
        rho_dry_theta_temp(j, k) = rho_dry_theta(shi(j), k);
        rho_dry_temp(j, k) = rho_dry(shi(j), k);
        r_rho_sh(j, k) = r_rho(shi(j), k);
        dr_across_rh_sh(j, k) = dr_across_rh(shi(j), k);
        dr_across_th_sh(j, k) = dr_across_th(shi(j), k);
      } }
    } }
    if (l_progn_tnuc) {
      { const int _e17 = n_sh;
      for (j = 1; j <= _e17; ++j) {
        tnuc_nlcl_sh(j) = tnuc_nlcl(shi(j));
      } }
    }
    if (l_conv_prog_precip) {
      { const int _e17 = nlev;
      for (k = 1; k <= _e17; ++k) {
        { const int _e18 = n_sh;
        for (j = 1; j <= _e18; ++j) {
          conv_prog_precip_sh(j, k) = conv_prog_precip(shi(j), k);
        } }
      } }
    }
    if (l_conv_prog_flx) {
      throw std::runtime_error("glue_conv_6a: lines 2338-2344 not ported (not run in the BOMEX reference)");
    }
    if ((iconv_shallow == 1)) {
      if (l_mr_physics) {
        { const int _e19 = nlev;
        for (k = 1; k <= _e19; ++k) {
          { const int _e20 = n_sh;
          for (j = 1; j <= _e20; ++j) {
            denom = (1.0 / ((1.0 + mt(shi(j), k))));
            q_sh(j, k) = (q(shi(j), k) * denom);
            qse_sh(j, k) = qse(shi(j), k);
            qcl_sh(j, k) = (qcl(shi(j), k) * denom);
            qcf_sh(j, k) = (qcf(shi(j), k) * denom);
          } }
        } }
      } else {
        throw std::runtime_error("glue_conv_6a: lines 2370-2379 not ported (not run in the BOMEX reference)");
      }
    }
    if (wtrac_conv_mod::l_wtrac_conv) throw std::runtime_error("glue_conv_6a: water tracers not ported");
    if (l_wtrac_conv) {
      throw std::runtime_error("glue_conv_6a: lines 2391-2392 not ported (not run in the BOMEX reference)");
    }
    { const int _e21 = nlev;
    for (k = 1; k <= _e21; ++k) {
      { const int _e22 = n_sh;
      for (j = 1; j <= _e22; ++j) {
        cf_liquid_sh(j, k) = cf_liquid(shi(j), k);
        cf_frozen_sh(j, k) = cf_frozen(shi(j), k);
      } }
    } }
    if (l_tracer) {
      { const int _e24 = ntra;
      for (ktra = 1; ktra <= _e24; ++ktra) {
        { const int _e25 = trlev;
        for (k = 1; k <= _e25; ++k) {
          { const int _e26 = n_sh;
          for (j = 1; j <= _e26; ++j) {
            tracer_sh(j, k, ktra) = tracer(shi(j), k, ktra);
          } }
        } }
        { const int _e27 = nlev;
        for (k = 1; k <= _e27; ++k) {
          { const int _e28 = n_sh;
          for (j = 1; j <= _e28; ++j) {
            dtrabydt_sh(j, k, ktra) = 0.0;
          } }
        } }
      } }
    }
    dt_dd_temp = A2<double>(1, n_sh, 1, nlev);
    dq_dd_temp = A2<double>(1, n_sh, 1, nlev);
    area_ud_temp = A2<double>(1, n_sh, 1, nlev);
    if ((iconv_shallow == 1)) {
      shallow_conv_6a(nbl, nlev, ntra, n_wtrac, n_cca_lev, n_sh, trlev, ptr(bland_sh), ptr(delthvu_sh), ptr(exner_rho_levels_sh), ptr(exner_layer_centres_sh), ptr(exner_layer_boundaries_sh), l_q_interact, l_tracer, ptr(ntml_sh), ptr(ntpar_sh), ptr(pstar_sh), ptr(p_layer_centres_sh), ptr(p_layer_boundaries_sh), ptr(z_theta_sh), ptr(z_rho_sh), ptr(r_theta_sh), ptr(r_rho_sh), ptr(rho_theta_sh), ptr(rho_dry_theta_temp), ptr(rho_dry_temp), ptr(r2rho_th_sh), ptr(r2rho_sh), ptr(dr_across_th_sh), ptr(dr_across_rh_sh), ptr(conv_prog_precip_sh), ptr(q_sh), ptr(th_sh), timestep, ptr(u_sh), ptr(v_sh), ptr(uw0_sh), ptr(vw0_sh), ptr(wstar_sh), ptr(wthvs_sh), ptr(entrain_coef_sh), ptr(delta_smag_sh), ptr(zlcl_uv_sh), ptr(tnuc_nlcl_sh), ptr(ztop_uv_sh), ptr(freeze_lev_sh), ptr(recip_pstar_sh), ptr(qse_sh), l_scm_convss_dg, ptr(ccp_strength_sh), ptr(cf_frozen_sh), ptr(cf_liquid_sh), ptr(qcf_sh), ptr(qcl_sh), ptr(tracer_sh), nullptr, ptr(w2p_sh), ptr(conv_prog_flx_sh), nullptr, ptr(cape_out_sh), ptr(cclwp_sh), ptr(ccw_sh), ptr(cca_sh), ptr(dbcfbydt_sh), ptr(dcffbydt_sh), ptr(dcflbydt_sh), ptr(dqbydt_sh), ptr(dqcfbydt_sh), ptr(dqclbydt_sh), ptr(dthbydt_sh), ptr(dubydt_sh), ptr(dvbydt_sh), ptr(dtrabydt_sh), ptr(detrain_up_sh), ptr(detrain_dwn_sh), ptr(entrain_up_sh), ptr(entrain_dwn_sh), ptr(iccb_sh), ptr(icct_sh), ptr(lcca_sh), ptr(lcbase_sh), ptr(lctop_sh), ptr(rain_sh), ptr(snow_sh), ptr(rain_3d_sh), ptr(snow_3d_sh), ptr(up_flux_sh), ptr(up_flux_half_sh), ptr(dwn_flux_sh), ptr(uw_shall_sh), ptr(vw_shall_sh), ptr(tcw_sh), ptr(cca_2d_sh), ptr(kterm_sh), ptr(ind_shall_sh), ptr(dt_dd_temp), ptr(dq_dd_temp), ptr(area_ud_temp));
    }
    { const int _e23 = n_sh;
    for (i = 1; i <= _e23; ++i) {
      cape_out(shi(i)) = cape_out_sh(i);
      cclwp(shi(i)) = cclwp_sh(i);
      iccb(shi(i)) = iccb_sh(i);
      icct(shi(i)) = icct_sh(i);
      lcca(shi(i)) = lcca_sh(i);
      lcbase(shi(i)) = lcbase_sh(i);
      lctop(shi(i)) = lctop_sh(i);
      rain(shi(i)) = rain_sh(i);
      snow(shi(i)) = snow_sh(i);
      precip_shall(shi(i)) = (rain_sh(i) + snow_sh(i));
      wstar_dn(shi(i)) = wstar_sh(i);
      wstar_up(shi(i)) = wstar_up_sh(i);
      mb1(shi(i)) = mb1_sh(i);
      mb2(shi(i)) = mb2_sh(i);
      ind_shall(shi(i)) = ind_shall_sh(i);
      kterm_shall(shi(i)) = kterm_sh(i);
      cca_2d(shi(i)) = cca_2d_sh(i);
    } }
    if (l_wtrac_conv) {
      throw std::runtime_error("glue_conv_6a: lines 2512-2519 not ported (not run in the BOMEX reference)");
    }
    if (l_mom) {
      { const int _e24 = nlev;
      for (k = 1; k <= _e24; ++k) {
        { const int _e25 = n_sh;
        for (i = 1; i <= _e25; ++i) {
          dubydt(shi(i), k) = dubydt_sh(i, k);
          dvbydt(shi(i), k) = dvbydt_sh(i, k);
        } }
      } }
    }
    if (flg_w_eqn) {
      { const int _e26 = nlev;
      for (k = 1; k <= _e26; ++k) {
        { const int _e27 = n_sh;
        for (i = 1; i <= _e27; ++i) {
          w2p(shi(i), k) = w2p_sh(i, k);
        } }
      } }
    }
    if (l_conv_prog_flx) {
      throw std::runtime_error("glue_conv_6a: lines 2544-2550 not ported (not run in the BOMEX reference)");
    }
    if (flg_area_ud) {
      { const int _e28 = nlev;
      for (k = 1; k <= _e28; ++k) {
        { const int _e29 = n_sh;
        for (i = 1; i <= _e29; ++i) {
          area_ud(shi(i), k) = area_ud_temp(i, k);
        } }
      } }
    }
    { const int _e30 = nlev;
    for (k = 1; k <= _e30; ++k) {
      { const int _e31 = n_sh;
      for (i = 1; i <= _e31; ++i) {
        dthbydt(shi(i), k) = dthbydt_sh(i, k);
        dcflbydt(shi(i), k) = dcflbydt_sh(i, k);
        dcffbydt(shi(i), k) = dcffbydt_sh(i, k);
        dbcfbydt(shi(i), k) = dbcfbydt_sh(i, k);
        ccw(shi(i), k) = ccw_sh(i, k);
        dt_dd(shi(i), k) = dt_dd_temp(i, k);
      } }
    } }
    { const int _e32 = n_cca_lev;
    for (k = 1; k <= _e32; ++k) {
      { const int _e33 = n_sh;
      for (i = 1; i <= _e33; ++i) {
        cca(shi(i), k) = cca_sh(i, k);
      } }
    } }
    { const int _e34 = n_sh;
    for (i = 1; i <= _e34; ++i) {
      iccb0(shi(i)) = iccb(shi(i));
      icct0(shi(i)) = icct(shi(i));
      cclwp0(shi(i)) = cclwp(shi(i));
      lcbase0(shi(i)) = lcbase(shi(i));
    } }
    { const int _e35 = nlev;
    for (k = 1; k <= _e35; ++k) {
      { const int _e36 = n_sh;
      for (i = 1; i <= _e36; ++i) {
        ccw0(shi(i), k) = (ccw_sh(i, k) * ccw_sh_knob);
      } }
    } }
    { const int _e37 = n_cca_lev;
    for (k = 1; k <= _e37; ++k) {
      { const int _e38 = n_sh;
      for (i = 1; i <= _e38; ++i) {
        cca0(shi(i), k) = (cca_sh(i, k) * cca_sh_knob);
      } }
    } }
    if (l_cca_sh_prog) {
      throw std::runtime_error("glue_conv_6a: lines 2610-2616 not ported (not run in the BOMEX reference)");
    }
    if (l_conv_hist) {
      throw std::runtime_error("glue_conv_6a: lines 2624-2646 not ported (not run in the BOMEX reference)");
    }
    if ((iconv_shallow == 1)) {
      if (l_mr_physics) {
        { const int _e39 = nlev;
        for (k = 1; k <= _e39; ++k) {
          { const int _e40 = n_sh;
          for (i = 1; i <= _e40; ++i) {
            denom = (1.0 + mt(shi(i), k));
            dqbydt(shi(i), k) = (denom * dqbydt_sh(i, k));
            dqclbydt(shi(i), k) = (denom * dqclbydt_sh(i, k));
            dqcfbydt(shi(i), k) = (denom * dqcfbydt_sh(i, k));
            dq_dd(shi(i), k) = (denom * dq_dd_temp(i, k));
          } }
        } }
      } else {
        throw std::runtime_error("glue_conv_6a: lines 2672-2681 not ported (not run in the BOMEX reference)");
      }
    } else {
      throw std::runtime_error("glue_conv_6a: lines 2689-2716 not ported (not run in the BOMEX reference)");
    }
    if (l_wtrac_conv) {
      throw std::runtime_error("glue_conv_6a: lines 2724-2726 not ported (not run in the BOMEX reference)");
    }
    if (flg_up_flx) {
      { const int _e41 = nlev;
      for (k = 1; k <= _e41; ++k) {
        { const int _e42 = n_sh;
        for (i = 1; i <= _e42; ++i) {
          up_flux(shi(i), k) = up_flux_sh(i, k);
        } }
      } }
    }
    if ((flg_up_flx_half && (iconv_shallow == 1))) {
      { const int _e43 = nlev;
      for (k = 1; k <= _e43; ++k) {
        { const int _e44 = n_sh;
        for (i = 1; i <= _e44; ++i) {
          up_flux_half(shi(i), k) = up_flux_half_sh(i, k);
        } }
      } }
    }
    if (flg_uw_shall) {
      { const int _e45 = nlev;
      for (k = 1; k <= _e45; ++k) {
        { const int _e46 = n_sh;
        for (i = 1; i <= _e46; ++i) {
          uw_shall(shi(i), k) = uw_shall_sh(i, k);
        } }
      } }
    }
    if (flg_vw_shall) {
      { const int _e47 = nlev;
      for (k = 1; k <= _e47; ++k) {
        { const int _e48 = n_sh;
        for (i = 1; i <= _e48; ++i) {
          vw_shall(shi(i), k) = vw_shall_sh(i, k);
        } }
      } }
    }
    if (flg_mf_shall) {
      { const int _e49 = nlev;
      for (k = 1; k <= _e49; ++k) {
        { const int _e50 = n_sh;
        for (i = 1; i <= _e50; ++i) {
          mf_shall(shi(i), k) = up_flux_sh(i, k);
        } }
      } }
    }
    if ((iconv_shallow == 1)) {
      if (flg_entr_up) {
        { const int _e51 = nlev;
        for (k = 1; k <= _e51; ++k) {
          { const int _e52 = n_sh;
          for (i = 1; i <= _e52; ++i) {
            entrain_up(shi(i), k) = entrain_up_sh(i, k);
          } }
        } }
      }
      if (flg_detr_up) {
        { const int _e53 = nlev;
        for (k = 1; k <= _e53; ++k) {
          { const int _e54 = n_sh;
          for (i = 1; i <= _e54; ++i) {
            detrain_up(shi(i), k) = detrain_up_sh(i, k);
          } }
        } }
      }
      if (flg_entr_dwn) {
        { const int _e55 = nlev;
        for (k = 1; k <= _e55; ++k) {
          { const int _e56 = n_sh;
          for (i = 1; i <= _e56; ++i) {
            entrain_dwn(shi(i), k) = entrain_dwn_sh(i, k);
          } }
        } }
      }
      if (flg_detr_dwn) {
        { const int _e57 = nlev;
        for (k = 1; k <= _e57; ++k) {
          { const int _e58 = n_sh;
          for (i = 1; i <= _e58; ++i) {
            detrain_dwn(shi(i), k) = detrain_dwn_sh(i, k);
          } }
        } }
      }
    }
    if (flg_dt_shall) {
      { const int _e59 = nlev;
      for (k = 1; k <= _e59; ++k) {
        { const int _e60 = n_sh;
        for (i = 1; i <= _e60; ++i) {
          dt_shall(shi(i), k) = dthbydt_sh(i, k);
        } }
      } }
    }
    if (flg_dq_shall) {
      { const int _e61 = nlev;
      for (k = 1; k <= _e61; ++k) {
        { const int _e62 = n_sh;
        for (i = 1; i <= _e62; ++i) {
          dq_shall(shi(i), k) = dqbydt_sh(i, k);
        } }
      } }
    }
    if (l_mom) {
      if (flg_du_shall) {
        { const int _e63 = nlev;
        for (k = 1; k <= _e63; ++k) {
          { const int _e64 = n_sh;
          for (i = 1; i <= _e64; ++i) {
            du_shall(shi(i), k) = dubydt_sh(i, k);
          } }
        } }
      }
      if (flg_dv_shall) {
        { const int _e65 = nlev;
        for (k = 1; k <= _e65; ++k) {
          { const int _e66 = n_sh;
          for (i = 1; i <= _e66; ++i) {
            dv_shall(shi(i), k) = dvbydt_sh(i, k);
          } }
        } }
      }
    }
    if (l_tracer) {
      { const int _e73 = ntra;
      for (ktra = 1; ktra <= _e73; ++ktra) {
        { const int _e74 = nlev;
        for (k = 1; k <= _e74; ++k) {
          { const int _e75 = n_sh;
          for (i = 1; i <= _e75; ++i) {
            dtrabydt(shi(i), k, ktra) = dtrabydt_sh(i, k, ktra);
          } }
        } }
      } }
    }
    { const int _e67 = nlev;
    for (k = 1; k <= _e67; ++k) {
      { const int _e68 = n_sh;
      for (i = 1; i <= _e68; ++i) {
        rain_3d(shi(i), k) = rain_3d_sh(i, k);
        snow_3d(shi(i), k) = snow_3d_sh(i, k);
      } }
    } }
    if (wtrac_conv_mod::l_wtrac_conv) throw std::runtime_error("glue_conv_6a: water tracers not ported");
  }
  if ((iconv_congestus == 1)) {
    throw std::runtime_error("glue_conv_6a: lines 2909-3477 not ported (not run in the BOMEX reference)");
  }
  if (((iconv_mid > 0) && (n_md > 0))) {
    { const int _e69 = n_md;
    for (i = 1; i <= _e69; ++i) {
      cca_2d_md(i) = 0.0;
    } }
    rho_dry_temp = A2<double>(1, n_md, 1, nlev);
    rho_dry_theta_temp = A2<double>(1, n_md, 1, nlev);
    j = 0;
    { const int _e70 = seg_size;
    for (i = 1; i <= _e70; ++i) {
      if (l_mid(i)) {
        j = (j + 1);
        mdi(j) = i;
      }
    } }
    { const auto _c71 = midtrig_opt;
    if (_c71 == mtrig_ntmlplus2) {
      throw std::runtime_error("glue_conv_6a: lines 3509-3516 not ported (not run in the BOMEX reference)");
    }
    else if (_c71 == mtrig_ntmlplus1) {
      throw std::runtime_error("glue_conv_6a: lines 3518-3525 not ported (not run in the BOMEX reference)");
    }
    else if (_c71 == mtrig_ntml) {
      { const int _e72 = n_md;
      for (i = 1; i <= _e72; ++i) {
        midtrig(i) = std::max<int>(std::max<int>(std::max<int>(ntml(mdi(i)), (kterm_shall(mdi(i)) + 1)), (kterm_congest(mdi(i)) + 1)), (kterm_deep(mdi(i)) + 1));
      } }
    }
    else if (_c71 == mtrig_surface) {
      { const int _e73 = n_md;
      for (i = 1; i <= _e73; ++i) {
        midtrig(i) = std::max<int>(std::max<int>(std::max<int>(1, (kterm_shall(mdi(i)) + 1)), (kterm_congest(mdi(i)) + 1)), (kterm_deep(mdi(i)) + 1));
      } }
    }
    }
    { const int _e74 = n_md;
    for (j = 1; j <= _e74; ++j) {
      bland_md(j) = bland(mdi(j));
      ntml_md(j) = ntml(mdi(j));
      ntpar_md(j) = ntpar(mdi(j));
      pstar_md(j) = pstar(mdi(j));
      recip_pstar_md(j) = recip_pstar(mdi(j));
      w_max_md(j) = w_max(mdi(j));
      freeze_lev_md(j) = freeze_lev(mdi(j));
      g_ccp_md(j) = g_ccp(mdi(j));
      h_ccp_md(j) = h_ccp(mdi(j));
      ccp_strength_md(j) = ccp_strength(mdi(j));
      ftl_md(j) = ftl(mdi(j));
      fqt_md(j) = fqt(mdi(j));
    } }
    { const int _e75 = nlev;
    for (k = 0; k <= _e75; ++k) {
      { const int _e76 = n_md;
      for (i = 1; i <= _e76; ++i) {
        p_layer_centres_md(i, k) = p_layer_centres(mdi(i), k);
        p_layer_boundaries_md(i, k) = p_layer_boundaries(mdi(i), k);
        exner_layer_centres_md(i, k) = exner_layer_centres(mdi(i), k);
        exner_layer_boundaries_md(i, k) = exner_layer_boundaries(mdi(i), k);
        r_theta_md(i, k) = r_theta(mdi(i), k);
      } }
    } }
    { const int _e77 = nlev;
    for (k = 1; k <= _e77; ++k) {
      { const int _e78 = n_md;
      for (i = 1; i <= _e78; ++i) {
        u_md(i, k) = u(mdi(i), k);
        v_md(i, k) = v(mdi(i), k);
        w_md(i, k) = w(mdi(i), k);
        th_md(i, k) = th(mdi(i), k);
        cf_liquid_md(i, k) = cf_liquid(mdi(i), k);
        cf_frozen_md(i, k) = cf_frozen(mdi(i), k);
        exner_rho_levels_md(i, k) = exner_rho_levels(mdi(i), k);
        z_theta_md(i, k) = z_theta(mdi(i), k);
        z_rho_md(i, k) = z_rho(mdi(i), k);
        r_rho_md(i, k) = r_rho(mdi(i), k);
        r2rho_th_md(i, k) = r2rho_th(mdi(i), k);
        r2rho_md(i, k) = r2rho(mdi(i), k);
        rho_theta_md(i, k) = rho_theta(mdi(i), k);
        rho_dry_theta_temp(i, k) = rho_dry_theta(mdi(i), k);
        rho_dry_temp(i, k) = rho_dry(mdi(i), k);
        rho_md(i, k) = rho(mdi(i), k);
        dr_across_th_md(i, k) = dr_across_th(mdi(i), k);
        dr_across_rh_md(i, k) = dr_across_rh(mdi(i), k);
      } }
    } }
    if (l_progn_tnuc) {
      { const int _e21 = nlev;
      for (k = 1; k <= _e21; ++k) {
        { const int _e22 = n_md;
        for (j = 1; j <= _e22; ++j) {
          tnuc_new_md(j, k) = tnuc_new(mdi(j), k);
        } }
      } }
    }
    if (l_conv_prog_precip) {
      { const int _e79 = nlev;
      for (k = 1; k <= _e79; ++k) {
        { const int _e80 = n_md;
        for (j = 1; j <= _e80; ++j) {
          conv_prog_precip_md(j, k) = conv_prog_precip(mdi(j), k);
        } }
      } }
    }
    if (l_conv_prog_flx) {
      throw std::runtime_error("glue_conv_6a: lines 3626-3632 not ported (not run in the BOMEX reference)");
    }
    { const int _e81 = n_md;
    for (i = 1; i <= _e81; ++i) {
      iccb_md(i) = iccb(mdi(i));
      icct_md(i) = icct(mdi(i));
    } }
    if ((iconv_mid == 1)) {
      if (l_mr_physics) {
        { const int _e82 = nlev;
        for (k = 1; k <= _e82; ++k) {
          { const int _e83 = n_md;
          for (j = 1; j <= _e83; ++j) {
            denom = (1.0 / ((1.0 + mt(mdi(j), k))));
            q_md(j, k) = (q(mdi(j), k) * denom);
            qse_md(j, k) = qse(mdi(j), k);
            qcl_md(j, k) = (qcl(mdi(j), k) * denom);
            qcf_md(j, k) = (qcf(mdi(j), k) * denom);
          } }
        } }
      } else {
        throw std::runtime_error("glue_conv_6a: lines 3665-3674 not ported (not run in the BOMEX reference)");
      }
    } else {
      throw std::runtime_error("glue_conv_6a: lines 3682-3735 not ported (not run in the BOMEX reference)");
    }
    if (wtrac_conv_mod::l_wtrac_conv) throw std::runtime_error("glue_conv_6a: water tracers not ported");
    if (l_wtrac_conv) {
      throw std::runtime_error("glue_conv_6a: lines 3745-3746 not ported (not run in the BOMEX reference)");
    }
    if (l_tracer) {
      { const int _e28 = ntra;
      for (ktra = 1; ktra <= _e28; ++ktra) {
        { const int _e29 = trlev;
        for (k = 1; k <= _e29; ++k) {
          { const int _e30 = n_md;
          for (i = 1; i <= _e30; ++i) {
            tracer_md(i, k, ktra) = tracer(mdi(i), k, ktra);
          } }
        } }
        { const int _e31 = nlev;
        for (k = 1; k <= _e31; ++k) {
          { const int _e32 = n_md;
          for (i = 1; i <= _e32; ++i) {
            dtrabydt_md(i, k, ktra) = 0.0;
          } }
        } }
      } }
    }
    dt_dd_temp = A2<double>(1, n_md, 1, nlev);
    dq_dd_temp = A2<double>(1, n_md, 1, nlev);
    area_ud_temp = A2<double>(1, n_md, 1, nlev);
    if ((iconv_mid == 1)) {
      mid_conv_6a(nbl, nlev, ntra, n_wtrac, n_cca_lev, n_md, trlev, ptr(bland_md), ptr(w_max_md), ptr(exner_rho_levels_md), ptr(exner_layer_centres_md), ptr(exner_layer_boundaries_md), l_q_interact, l_tracer, ptr(midtrig), ptr(ntml_md), ptr(ntpar_md), ptr(freeze_lev_md), ptr(pstar_md), ptr(p_layer_centres_md), ptr(p_layer_boundaries_md), ptr(z_theta_md), ptr(z_rho_md), ptr(r_theta_md), ptr(r_rho_md), ptr(rho_theta_md), ptr(rho_md), ptr(rho_dry_theta_temp), ptr(rho_dry_temp), ptr(r2rho_th_md), ptr(r2rho_md), ptr(dr_across_th_md), ptr(dr_across_rh_md), ptr(conv_prog_precip_md), ptr(q_md), ptr(th_md), timestep, ptr(ftl_md), ptr(fqt_md), ptr(u_md), ptr(v_md), ptr(w_md), ptr(recip_pstar_md), ptr(qse_md), l_scm_convss_dg, ptr(g_ccp_md), ptr(h_ccp_md), ptr(ccp_strength_md), ptr(cf_frozen_md), ptr(cf_liquid_md), ptr(qcf_md), ptr(qcl_md), ptr(tracer_md), nullptr, ptr(w2p_md), ptr(conv_prog_flx_md), nullptr, ptr(cape_out_md), ptr(cclwp_md), ptr(ccw_md), ptr(cca_md), ptr(dbcfbydt_md), ptr(dcffbydt_md), ptr(dcflbydt_md), ptr(dqbydt_md), ptr(dqcfbydt_md), ptr(dqclbydt_md), ptr(dthbydt_md), ptr(dubydt_md), ptr(dvbydt_md), ptr(dtrabydt_md), ptr(detrain_up_md), ptr(detrain_dwn_md), ptr(entrain_up_md), ptr(entrain_dwn_md), ptr(iccb_md), ptr(icct_md), ptr(lcca_md), ptr(lcbase_md), ptr(lctop_md), ptr(rain_md), ptr(snow_md), ptr(rain_3d_md), ptr(snow_3d_md), ptr(up_flux_md), ptr(up_flux_half_md), ptr(dwn_flux_md), ptr(l_mid_md), ptr(cca_2d_md), ptr(uw_mid_md), ptr(vw_mid_md), ptr(cfl_limited_md), ptr(dt_dd_temp), ptr(dq_dd_temp), ptr(area_ud_temp), error_point, ptr(tnuc_new_md));
      if ((error_point != 0)) {
        throw std::runtime_error("glue_conv_6a: lines 3821-3826 not ported (not run in the BOMEX reference)");
      }
    } else {
      throw std::runtime_error("glue_conv_6a: lines 3831-3833 not ported (not run in the BOMEX reference)");
    }
    { const int _e84 = n_md;
    for (i = 1; i <= _e84; ++i) {
      if (((iccb_md(i) > 0) && (icct_md(i) > 0))) {
        iccb(mdi(i)) = iccb_md(i);
        icct(mdi(i)) = icct_md(i);
      }
      if ((!cumulus_bl(mdi(i)))) {
        lcca(mdi(i)) = lcca_md(i);
        lcbase(mdi(i)) = lcbase_md(i);
        lctop(mdi(i)) = lctop_md(i);
      }
    } }
    { const int _e85 = n_md;
    for (i = 1; i <= _e85; ++i) {
      cape_out(mdi(i)) = (cape_out(mdi(i)) + cape_out_md(i));
      cclwp(mdi(i)) = (cclwp(mdi(i)) + cclwp_md(i));
      rain(mdi(i)) = (rain(mdi(i)) + rain_md(i));
      snow(mdi(i)) = (snow(mdi(i)) + snow_md(i));
      precip_mid(mdi(i)) = (rain_md(i) + snow_md(i));
      mid_cfl_limited(mdi(i)) = cfl_limited_md(i);
      l_mid_all(mdi(i)) = l_mid_md(i);
    } }
    if (l_wtrac_conv) {
      throw std::runtime_error("glue_conv_6a: lines 3883-3892 not ported (not run in the BOMEX reference)");
    }
    { const int _e86 = nlev;
    for (k = 1; k <= _e86; ++k) {
      { const int _e87 = n_md;
      for (i = 1; i <= _e87; ++i) {
        rain_3d(mdi(i), k) = (rain_3d(mdi(i), k) + rain_3d_md(i, k));
        snow_3d(mdi(i), k) = (snow_3d(mdi(i), k) + snow_3d_md(i, k));
      } }
    } }
    if (l_mom) {
      if (flg_uw_mid) {
        { const int _e88 = nlev;
        for (k = 1; k <= _e88; ++k) {
          { const int _e89 = n_md;
          for (i = 1; i <= _e89; ++i) {
            uw_mid(mdi(i), k) = (uw_mid(mdi(i), k) + uw_mid_md(i, k));
          } }
        } }
      }
      if (flg_vw_mid) {
        { const int _e90 = nlev;
        for (k = 1; k <= _e90; ++k) {
          { const int _e91 = n_md;
          for (i = 1; i <= _e91; ++i) {
            vw_mid(mdi(i), k) = (vw_mid(mdi(i), k) + vw_mid_md(i, k));
          } }
        } }
      }
      { const int _e92 = nlev;
      for (k = 1; k <= _e92; ++k) {
        { const int _e93 = n_md;
        for (i = 1; i <= _e93; ++i) {
          dubydt(mdi(i), k) = (dubydt(mdi(i), k) + dubydt_md(i, k));
          dvbydt(mdi(i), k) = (dvbydt(mdi(i), k) + dvbydt_md(i, k));
        } }
      } }
    }
    { const int _e94 = nlev;
    for (k = 1; k <= _e94; ++k) {
      { const int _e95 = n_md;
      for (i = 1; i <= _e95; ++i) {
        dthbydt(mdi(i), k) = (dthbydt(mdi(i), k) + dthbydt_md(i, k));
        dcflbydt(mdi(i), k) = (dcflbydt(mdi(i), k) + dcflbydt_md(i, k));
        dcffbydt(mdi(i), k) = (dcffbydt(mdi(i), k) + dcffbydt_md(i, k));
        dbcfbydt(mdi(i), k) = (dbcfbydt(mdi(i), k) + dbcfbydt_md(i, k));
        ccw(mdi(i), k) = (ccw(mdi(i), k) + ccw_md(i, k));
        dt_dd(mdi(i), k) = (dt_dd(mdi(i), k) + dt_dd_temp(i, k));
      } }
    } }
    { const int _e96 = n_cca_lev;
    for (k = 1; k <= _e96; ++k) {
      { const int _e97 = n_md;
      for (i = 1; i <= _e97; ++i) {
        cca(mdi(i), k) = (cca(mdi(i), k) + cca_md(i, k));
      } }
    } }
    if (flg_w_eqn) {
      { const int _e98 = nlev;
      for (k = 1; k <= _e98; ++k) {
        { const int _e99 = n_md;
        for (i = 1; i <= _e99; ++i) {
          w2p(mdi(i), k) = (w2p(mdi(i), k) + w2p_md(i, k));
        } }
      } }
    }
    if (l_conv_prog_flx) {
      throw std::runtime_error("glue_conv_6a: lines 3967-3973 not ported (not run in the BOMEX reference)");
    }
    if (flg_area_ud) {
      { const int _e100 = nlev;
      for (k = 1; k <= _e100; ++k) {
        { const int _e101 = n_md;
        for (i = 1; i <= _e101; ++i) {
          area_ud(mdi(i), k) = (area_ud(mdi(i), k) + area_ud_temp(i, k));
        } }
      } }
    }
    { const int _e102 = n_md;
    for (i = 1; i <= _e102; ++i) {
      cclwp0(mdi(i)) = cclwp(mdi(i));
      iccb0(mdi(i)) = iccb(mdi(i));
      icct0(mdi(i)) = icct(mdi(i));
      lcbase0(mdi(i)) = lcbase(mdi(i));
    } }
    { const int _e103 = nlev;
    for (k = 1; k <= _e103; ++k) {
      { const int _e104 = n_md;
      for (i = 1; i <= _e104; ++i) {
        ccw0(mdi(i), k) = (ccw0(mdi(i), k) + (ccw_md(i, k) * ccw_md_knob));
      } }
    } }
    { const int _e105 = n_cca_lev;
    for (k = 1; k <= _e105; ++k) {
      { const int _e106 = n_md;
      for (i = 1; i <= _e106; ++i) {
        cca0(mdi(i), k) = (cca0(mdi(i), k) + (cca_md(i, k) * cca_md_knob));
      } }
    } }
    { const int _e107 = n_md;
    for (i = 1; i <= _e107; ++i) {
      cca_2d(mdi(i)) = (cca_2d(mdi(i)) + cca_2d_md(i));
    } }
    if (l_cca_md_prog) {
      throw std::runtime_error("glue_conv_6a: lines 4040-4046 not ported (not run in the BOMEX reference)");
    }
    if ((iconv_mid == 1)) {
      if (l_mr_physics) {
        { const int _e108 = nlev;
        for (k = 1; k <= _e108; ++k) {
          { const int _e109 = n_md;
          for (i = 1; i <= _e109; ++i) {
            denom = (1.0 + mt(mdi(i), k));
            dqbydt(mdi(i), k) = (dqbydt(mdi(i), k) + (denom * dqbydt_md(i, k)));
            dqclbydt(mdi(i), k) = (dqclbydt(mdi(i), k) + (denom * dqclbydt_md(i, k)));
            dqcfbydt(mdi(i), k) = (dqcfbydt(mdi(i), k) + (denom * dqcfbydt_md(i, k)));
            dq_dd(mdi(i), k) = (dq_dd(mdi(i), k) + (denom * dq_dd_temp(i, k)));
          } }
        } }
      } else {
        throw std::runtime_error("glue_conv_6a: lines 4072-4081 not ported (not run in the BOMEX reference)");
      }
    } else {
      throw std::runtime_error("glue_conv_6a: lines 4089-4116 not ported (not run in the BOMEX reference)");
    }
    if (l_wtrac_conv) {
      throw std::runtime_error("glue_conv_6a: lines 4124-4126 not ported (not run in the BOMEX reference)");
    }
    if (flg_up_flx) {
      { const int _e110 = nlev;
      for (k = 1; k <= _e110; ++k) {
        { const int _e111 = n_md;
        for (i = 1; i <= _e111; ++i) {
          up_flux(mdi(i), k) = (up_flux(mdi(i), k) + up_flux_md(i, k));
        } }
      } }
    }
    if (flg_up_flx_half) {
      { const int _e112 = nlev;
      for (k = 1; k <= _e112; ++k) {
        { const int _e113 = n_md;
        for (i = 1; i <= _e113; ++i) {
          up_flux_half(mdi(i), k) = (up_flux_half(mdi(i), k) + up_flux_half_md(i, k));
        } }
      } }
    }
    if (flg_dwn_flx) {
      { const int _e114 = nlev;
      for (k = 1; k <= _e114; ++k) {
        { const int _e115 = n_md;
        for (i = 1; i <= _e115; ++i) {
          dwn_flux(mdi(i), k) = (dwn_flux(mdi(i), k) + dwn_flux_md(i, k));
        } }
      } }
    }
    if (flg_entr_up) {
      { const int _e116 = nlev;
      for (k = 1; k <= _e116; ++k) {
        { const int _e117 = n_md;
        for (i = 1; i <= _e117; ++i) {
          entrain_up(mdi(i), k) = (entrain_up(mdi(i), k) + entrain_up_md(i, k));
        } }
      } }
    }
    if (flg_detr_up) {
      { const int _e118 = nlev;
      for (k = 1; k <= _e118; ++k) {
        { const int _e119 = n_md;
        for (i = 1; i <= _e119; ++i) {
          detrain_up(mdi(i), k) = (detrain_up(mdi(i), k) + detrain_up_md(i, k));
        } }
      } }
    }
    if (flg_entr_dwn) {
      { const int _e120 = nlev;
      for (k = 1; k <= _e120; ++k) {
        { const int _e121 = n_md;
        for (i = 1; i <= _e121; ++i) {
          entrain_dwn(mdi(i), k) = (entrain_dwn(mdi(i), k) + entrain_dwn_md(i, k));
        } }
      } }
    }
    if (flg_detr_dwn) {
      { const int _e122 = nlev;
      for (k = 1; k <= _e122; ++k) {
        { const int _e123 = n_md;
        for (i = 1; i <= _e123; ++i) {
          detrain_dwn(mdi(i), k) = (detrain_dwn(mdi(i), k) + detrain_dwn_md(i, k));
        } }
      } }
    }
    if (flg_mf_midlev) {
      { const int _e124 = nlev;
      for (k = 1; k <= _e124; ++k) {
        { const int _e125 = n_md;
        for (i = 1; i <= _e125; ++i) {
          mf_midlev(mdi(i), k) = up_flux_md(i, k);
        } }
      } }
    }
    if (flg_dt_midlev) {
      { const int _e126 = nlev;
      for (k = 1; k <= _e126; ++k) {
        { const int _e127 = n_md;
        for (i = 1; i <= _e127; ++i) {
          dt_midlev(mdi(i), k) = dthbydt_md(i, k);
        } }
      } }
    }
    if (flg_dq_midlev) {
      { const int _e128 = nlev;
      for (k = 1; k <= _e128; ++k) {
        { const int _e129 = n_md;
        for (i = 1; i <= _e129; ++i) {
          dq_midlev(mdi(i), k) = dqbydt_md(i, k);
        } }
      } }
    }
    if (l_mom) {
      if (flg_du_midlev) {
        { const int _e130 = nlev;
        for (k = 1; k <= _e130; ++k) {
          { const int _e131 = n_md;
          for (i = 1; i <= _e131; ++i) {
            du_midlev(mdi(i), k) = dubydt_md(i, k);
          } }
        } }
      }
      if (flg_dv_midlev) {
        { const int _e132 = nlev;
        for (k = 1; k <= _e132; ++k) {
          { const int _e133 = n_md;
          for (i = 1; i <= _e133; ++i) {
            dv_midlev(mdi(i), k) = dvbydt_md(i, k);
          } }
        } }
      }
    }
    if (l_tracer) {
      { const int _e83 = ntra;
      for (ktra = 1; ktra <= _e83; ++ktra) {
        { const int _e84 = nlev;
        for (k = 1; k <= _e84; ++k) {
          { const int _e85 = n_md;
          for (i = 1; i <= _e85; ++i) {
            dtrabydt(mdi(i), k, ktra) = (dtrabydt(mdi(i), k, ktra) + dtrabydt_md(i, k, ktra));
          } }
        } }
      } }
    }
    if (wtrac_conv_mod::l_wtrac_conv) throw std::runtime_error("glue_conv_6a: water tracers not ported");
  }
  nconv_all = 0;
  { const int _e134 = seg_size;
  for (i = 1; i <= _e134; ++i) {
    if ((cumulus_bl(i) || l_mid_all(i))) {
      nconv_all = (nconv_all + 1);
      index1(nconv_all) = i;
    }
  } }
  if ((l_tracer && ((nconv_all > 0)))) {
    { const int _e87 = ntra;
    for (ktra = 1; ktra <= _e87; ++ktra) {
      { const int _e88 = nconv_all;
      for (i = 1; i <= _e88; ++i) {
        limited_step(i) = timestep;
      } }
      { const int _e89 = nlev;
      for (k = 1; k <= _e89; ++k) {
        { const int _e90 = nconv_all;
        for (j = 1; j <= _e90; ++j) {
          i = index1(j);
          if ((dtrabydt(i, k, ktra) < 0.0)) {
            step_test(j) = ((0.9999 * std::abs(tracer(i, k, ktra))) / (std::abs(dtrabydt(i, k, ktra)) + safety_margin));
            if ((step_test(j) < limited_step(j))) {
              limited_step(j) = step_test(j);
            }
          }
        } }
      } }
      { const int _e91 = nlev;
      for (k = 1; k <= _e91; ++k) {
        { const int _e92 = nconv_all;
        for (j = 1; j <= _e92; ++j) {
          i = index1(j);
          tracer(i, k, ktra) = (tracer(i, k, ktra) + (dtrabydt(i, k, ktra) * limited_step(j)));
        } }
      } }
    } }
  }
  { const int _e135 = seg_size;
  for (i = 1; i <= _e135; ++i) {
    cca(i, n_cca_lev) = 0.0;
    cca0(i, n_cca_lev) = 0.0;
  } }
  if ((std::max<int>(std::max<int>(n_dp, n_sh), n_md) > 0)) {
  }
  return;
}

}  // namespace lfric::physics
