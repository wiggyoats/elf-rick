// mid_conv_mod-6a (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/mid_conv_mod-6a.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/fortran.hpp"
#include "support/farray.hpp"
#include "support/f2c_rt.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/wtrac_conv_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/cv_run_mod.hpp"
#include "science/physics_schemes/um/modules/cv_param_mod.hpp"
#include "science/physics_schemes/um/modules/cv_dependent_switch_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/cv_stash_flg_mod.hpp"
#include "science/physics_schemes/um/modules/layer_cn_6a_mod.hpp"
#include "science/physics_schemes/um/flag_wet-flagw3c.hpp"
#include "science/physics_schemes/um/layer_cn_mod-6a.hpp"
#include "science/physics_schemes/um/lift_par_mod-6a.hpp"
#include "science/physics_schemes/um/water_loading_mod-6a.hpp"
#include "science/physics_schemes/um/lift_undil_par_mod-6a.hpp"
#include "science/physics_schemes/um/convec2_mod-6a.hpp"
#include "science/physics_schemes/um/dd_call-ddcall6a.hpp"
#include "science/physics_schemes/um/evap_bcb_nodd-evapud6a.hpp"
#include "science/physics_schemes/um/cmt_heating_mod-6a.hpp"
#include "science/physics_schemes/um/cor_engy_mod-6a.hpp"
#include "science/physics_schemes/um/correct_small_q_conv.hpp"
#include "science/physics_schemes/um/calc_3d_cca-cal3dcca.hpp"

namespace lfric::physics {

// mid_conv_6a (mid_conv_mod-6a.f90 lines 47-3007)
void mid_conv_6a(int nbl, int nlev, int ntra, int n_wtrac, int n_cca_lev, int npnts, int trlev, lg* bland_p, double* w_max_p, double* exner_rho_p, double* exner_layer_centres_p, double* exner_layer_boundaries_p, lg l_q_interact, lg l_tracer, int* midtrig_p, int* ntml_p, int* ntpar_p, int* freeze_lev_p, double* pstar_p, double* p_layer_centres_p, double* p_layer_boundaries_p, double* z_theta_p, double* z_rho_p, double* r_theta_p, double* r_rho_p, double* rho_theta_p, double* rho_p, double* rho_dry_theta_p, double* rho_dry_p, double* r2rho_th_p, double* r2rho_p, double* dr_across_th_p, double* dr_across_rh_p, double* conv_prog_precip_p, double* q_p, double* th_p, double timestep, double* ftl_p, double* fqt_p, double* u_p, double* v_p, double* w_p, double* recip_pstar_p, double* qse_p, lg l_scm_convss_dg, double* g_ccp_p, double* h_ccp_p, double* ccp_strength_p, double* cf_frozen_p, double* cf_liquid_p, double* qcf_p, double* qcl_p, double* tracer_p, void* wtrac_e_p, double* w2p_p, double* conv_prog_flx_p, void* scm_convss_dg_p, double* cape_out_p, double* cclwp_p, double* ccw_p, double* cca_p, double* dbcfbydt_p, double* dcffbydt_p, double* dcflbydt_p, double* dqbydt_p, double* dqcfbydt_p, double* dqclbydt_p, double* dthbydt_p, double* dubydt_p, double* dvbydt_p, double* dtrabydt_p, double* detrain_up_p, double* detrain_dwn_p, double* entrain_up_p, double* entrain_dwn_p, int* iccb_p, int* icct_p, double* lcca_p, int* lcbase_p, int* lctop_p, double* rain_p, double* snow_p, double* rain_3d_p, double* snow_3d_p, double* up_flux_p, double* up_flux_half_p, double* dwn_flux_p, lg* l_mid_all_p, double* cca_2d_p, double* uw_mid_p, double* vw_mid_p, double* cfl_limited_p, double* dt_dd_p, double* dq_dd_p, double* area_ud_p, int& error_point, double* tnuc_new_p) {
  using water_constants_mod::lc;
  using planet_constants_mod::ls;
  using planet_constants_mod::cp;
  using planet_constants_mod::c_virtual;
  using planet_constants_mod::g;
  using cv_run_mod::l_mom;
  using cv_run_mod::l_eman_dd;
  using cv_run_mod::cldbase_opt_md;
  using cv_run_mod::cape_timescale;
  using cv_run_mod::mid_cmt_opt;
  using cv_run_mod::mid_cnv_pmin;
  using cv_run_mod::cca2d_md_opt;
  using cv_run_mod::l_anvil;
  using cv_run_mod::l_cv_conserve_check;
  using cv_run_mod::l_cmt_heating;
  using cv_run_mod::tice;
  using cv_run_mod::l_fcape;
  using cv_run_mod::l_prog_pert;
  using cv_run_mod::l_conv_prog_flx;
  using cv_run_mod::cape_ts_min;
  using cv_run_mod::cape_ts_max;
  using cv_run_mod::cnv_cold_pools;
  using cv_run_mod::l_ccp_parcel_md;
  using cv_run_mod::md_pert_opt;
  using cv_run_mod::efrac;
  using cv_run_mod::thpixs_mid;
  using cv_param_mod::total_condensed_water;
  using cv_param_mod::srf_precip;
  using cv_param_mod::avg_mass_flux;
  using cv_param_mod::w_cca;
  using cv_param_mod::xsbmin;
  using cv_param_mod::mparb;
  using cv_param_mod::c_mid;
  using cv_param_mod::d_mid;
  using cv_param_mod::delthst;
  using cv_param_mod::term_undil;
  using cv_param_mod::ccp_off;
  using cv_param_mod::md_pert_orig;
  using cv_param_mod::md_pert_efrac;
  using cv_param_mod::md_pert_bowen;
  using cv_dependent_switch_mod::md_on;
  using cv_dependent_switch_mod::md_new_termc;
  using mphys_inputs_mod::l_progn_tnuc;
  using cv_stash_flg_mod::flg_up_flx;
  using cv_stash_flg_mod::flg_up_flx_half;
  using cv_stash_flg_mod::flg_dwn_flx;
  using cv_stash_flg_mod::flg_entr_up;
  using cv_stash_flg_mod::flg_detr_up;
  using cv_stash_flg_mod::flg_entr_dwn;
  using cv_stash_flg_mod::flg_detr_dwn;
  using cv_stash_flg_mod::flg_mf_midlev;
  using cv_stash_flg_mod::flg_area_ud;
  using layer_cn_6a_mod::midlevel;
  using wtrac_conv_mod::l_wtrac_conv;
  V1<lg> bland{bland_p, 1};
  V1<double> w_max{w_max_p, 1};
  V2<double> exner_rho{exner_rho_p, 1, (npnts), 1};
  V2<double> exner_layer_centres{exner_layer_centres_p, 1, (npnts), 0};
  V2<double> exner_layer_boundaries{exner_layer_boundaries_p, 1, (npnts), 0};
  V1<int> midtrig{midtrig_p, 1};
  V1<int> ntml{ntml_p, 1};
  V1<int> ntpar{ntpar_p, 1};
  V1<int> freeze_lev{freeze_lev_p, 1};
  V1<double> pstar{pstar_p, 1};
  V2<double> p_layer_centres{p_layer_centres_p, 1, (npnts), 0};
  V2<double> p_layer_boundaries{p_layer_boundaries_p, 1, (npnts), 0};
  V2<double> z_theta{z_theta_p, 1, (npnts), 1};
  V2<double> z_rho{z_rho_p, 1, (npnts), 1};
  V2<double> r_theta{r_theta_p, 1, (npnts), 0};
  V2<double> r_rho{r_rho_p, 1, (npnts), 1};
  V2<double> rho_theta{rho_theta_p, 1, (npnts), 1};
  V2<double> rho{rho_p, 1, (npnts), 1};
  V2<double> rho_dry_theta{rho_dry_theta_p, 1, (npnts), 1};
  V2<double> rho_dry{rho_dry_p, 1, (npnts), 1};
  V2<double> r2rho_th{r2rho_th_p, 1, (npnts), 1};
  V2<double> r2rho{r2rho_p, 1, (npnts), 1};
  V2<double> dr_across_th{dr_across_th_p, 1, (npnts), 1};
  V2<double> dr_across_rh{dr_across_rh_p, 1, (npnts), 1};
  V2<double> conv_prog_precip{conv_prog_precip_p, 1, (npnts), 1};
  V2<double> q{q_p, 1, (npnts), 1};
  V2<double> th{th_p, 1, (npnts), 1};
  V1<double> ftl{ftl_p, 1};
  V1<double> fqt{fqt_p, 1};
  V2<double> u{u_p, 1, (npnts), 1};
  V2<double> v{v_p, 1, (npnts), 1};
  V2<double> w{w_p, 1, (npnts), 1};
  V1<double> recip_pstar{recip_pstar_p, 1};
  V2<double> qse{qse_p, 1, (npnts), 1};
  V1<double> g_ccp{g_ccp_p, 1};
  V1<double> h_ccp{h_ccp_p, 1};
  V1<double> ccp_strength{ccp_strength_p, 1};
  V2<double> cf_frozen{cf_frozen_p, 1, (npnts), 1};
  V2<double> cf_liquid{cf_liquid_p, 1, (npnts), 1};
  V2<double> qcf{qcf_p, 1, (npnts), 1};
  V2<double> qcl{qcl_p, 1, (npnts), 1};
  V3<double> tracer{tracer_p, 1, (npnts), 1, (trlev), 1};
  V2<double> w2p{w2p_p, 1, (npnts), 1};
  V2<double> conv_prog_flx{conv_prog_flx_p, 1, (npnts), 1};
  V1<double> cape_out{cape_out_p, 1};
  V1<double> cclwp{cclwp_p, 1};
  V2<double> ccw{ccw_p, 1, (npnts), 1};
  V2<double> cca{cca_p, 1, (npnts), 1};
  V2<double> dbcfbydt{dbcfbydt_p, 1, (npnts), 1};
  V2<double> dcffbydt{dcffbydt_p, 1, (npnts), 1};
  V2<double> dcflbydt{dcflbydt_p, 1, (npnts), 1};
  V2<double> dqbydt{dqbydt_p, 1, (npnts), 1};
  V2<double> dqcfbydt{dqcfbydt_p, 1, (npnts), 1};
  V2<double> dqclbydt{dqclbydt_p, 1, (npnts), 1};
  V2<double> dthbydt{dthbydt_p, 1, (npnts), 1};
  V2<double> dubydt{dubydt_p, 1, (npnts), 1};
  V2<double> dvbydt{dvbydt_p, 1, (npnts), 1};
  V3<double> dtrabydt{dtrabydt_p, 1, (npnts), 1, (nlev), 1};
  V2<double> detrain_up{detrain_up_p, 1, (npnts), 1};
  V2<double> detrain_dwn{detrain_dwn_p, 1, (npnts), 1};
  V2<double> entrain_up{entrain_up_p, 1, (npnts), 1};
  V2<double> entrain_dwn{entrain_dwn_p, 1, (npnts), 1};
  V1<int> iccb{iccb_p, 1};
  V1<int> icct{icct_p, 1};
  V1<double> lcca{lcca_p, 1};
  V1<int> lcbase{lcbase_p, 1};
  V1<int> lctop{lctop_p, 1};
  V1<double> rain{rain_p, 1};
  V1<double> snow{snow_p, 1};
  V2<double> rain_3d{rain_3d_p, 1, (npnts), 1};
  V2<double> snow_3d{snow_3d_p, 1, (npnts), 1};
  V2<double> up_flux{up_flux_p, 1, (npnts), 1};
  V2<double> up_flux_half{up_flux_half_p, 1, (npnts), 1};
  V2<double> dwn_flux{dwn_flux_p, 1, (npnts), 1};
  V1<lg> l_mid_all{l_mid_all_p, 1};
  V1<double> cca_2d{cca_2d_p, 1};
  V2<double> uw_mid{uw_mid_p, 1, (npnts), 1};
  V2<double> vw_mid{vw_mid_p, 1, (npnts), 1};
  V1<double> cfl_limited{cfl_limited_p, 1};
  V2<double> dt_dd{dt_dd_p, 1, (npnts), 1};
  V2<double> dq_dd{dq_dd_p, 1, (npnts), 1};
  V2<double> area_ud{area_ud_p, 1, (npnts), 1};
  V2<double> tnuc_new{tnuc_new_p, 1, (npnts), 1};
  const double cfl_limit = 1.0;
  const double minflx = std::numeric_limits<double>::min();
  const double qmin = 1.0e-8;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "MID_CONV_6A";
  [[maybe_unused]] A1<double> zkm1(1, npnts);
  [[maybe_unused]] A1<double> entrain_coef(1, npnts);
  [[maybe_unused]] A1<int> index1(1, npnts);
  [[maybe_unused]] A1<int> index2(1, npnts);
  [[maybe_unused]] int ncposs = uninit_value<int>();
  [[maybe_unused]] int nconv = uninit_value<int>();
  [[maybe_unused]] A1<double> amdetk(1, npnts);
  [[maybe_unused]] A1<double> cape(1, npnts);
  [[maybe_unused]] A1<double> fcape(1, npnts);
  [[maybe_unused]] A1<double> dcpbydt(1, npnts);
  [[maybe_unused]] A1<double> depth(1, npnts);
  [[maybe_unused]] A1<double> eminds(1, npnts);
  [[maybe_unused]] A1<double> ekp14(1, npnts);
  [[maybe_unused]] A1<double> ekp34(1, npnts);
  [[maybe_unused]] A1<double> exk(1, npnts);
  [[maybe_unused]] A1<double> exkp1(1, npnts);
  [[maybe_unused]] A1<double> flxmax(1, npnts);
  [[maybe_unused]] A1<double> flx_init(1, npnts);
  [[maybe_unused]] A1<double> flx_init_new(1, npnts);
  [[maybe_unused]] A1<double> flxmax_init(1, npnts);
  [[maybe_unused]] A1<double> flxbyrho_int(1, npnts);
  [[maybe_unused]] A1<double> tcw(1, npnts);
  [[maybe_unused]] A1<double> tot_mass_mean(1, npnts);
  [[maybe_unused]] A1<double> max_cfl(1, npnts);
  [[maybe_unused]] double decay_amount = uninit_value<double>();
  [[maybe_unused]] A2<double> tmp_conv_prog_flx(1, npnts, 1, nlev);
  [[maybe_unused]] A2<double> precip(1, npnts, 1, nlev);
  [[maybe_unused]] A1<double> pk(1, npnts);
  [[maybe_unused]] A1<double> pkp1(1, npnts);
  [[maybe_unused]] A1<double> delpk(1, npnts);
  [[maybe_unused]] A1<double> delpkp1(1, npnts);
  [[maybe_unused]] A1<double> delpkp12(1, npnts);
  [[maybe_unused]] A1<double> delp_uv_k(1, npnts);
  [[maybe_unused]] A1<double> delp_uv_kp1(1, npnts);
  [[maybe_unused]] A1<double> rhum(1, npnts);
  [[maybe_unused]] A1<double> wsc_o_mb(1, npnts);
  [[maybe_unused]] A1<lg> bgmk(1, npnts);
  [[maybe_unused]] A1<lg> blatent(1, npnts);
  [[maybe_unused]] A2<lg> bwater(1, npnts, 1, nlev);
  [[maybe_unused]] A1<lg> bterm(1, npnts);
  [[maybe_unused]] A1<lg> bconv(1, npnts);
  [[maybe_unused]] A1<lg> bcposs(1, npnts);
  [[maybe_unused]] A1<lg> binit(1, npnts);
  [[maybe_unused]] double qpi = uninit_value<double>();
  [[maybe_unused]] A2<double> qp(1, npnts, 1, nlev);
  [[maybe_unused]] double thpi = uninit_value<double>();
  [[maybe_unused]] A2<double> thp(1, npnts, 1, nlev);
  [[maybe_unused]] A2<double> up(1, npnts, 1, nlev);
  [[maybe_unused]] A2<double> vp(1, npnts, 1, nlev);
  [[maybe_unused]] A3<double> trap(1, npnts, 1, nlev, 1, ntra);
  [[maybe_unused]] A2<double> flx(1, npnts, 1, nlev);
  [[maybe_unused]] A2<double> xsbmin_v(1, npnts, 1, nlev);
  [[maybe_unused]] A2<double> thpixs_v(1, npnts, 1, nlev);
  [[maybe_unused]] A2<double> qpixs_v(1, npnts, 1, nlev);
  [[maybe_unused]] A3<double> qpixs_v_wtrac;
  [[maybe_unused]] double ratio_wt = uninit_value<double>();
  [[maybe_unused]] A1<double> dpmin(1, npnts);
  [[maybe_unused]] A2<double> pert_scale(1, npnts, 1, nlev);
  [[maybe_unused]] A2<double> qclp(1, npnts, 1, nlev);
  [[maybe_unused]] A2<double> qcfp(1, npnts, 1, nlev);
  [[maybe_unused]] double el = uninit_value<double>();
  [[maybe_unused]] double denom = uninit_value<double>();
  [[maybe_unused]] double tmp_efrac = uninit_value<double>();
  [[maybe_unused]] double wght_efrac = uninit_value<double>();
  [[maybe_unused]] A2<double> qu(1, npnts, 1, nlev);
  [[maybe_unused]] A2<double> thu(1, npnts, 1, nlev);
  [[maybe_unused]] A1<int> kterm(1, npnts);
  [[maybe_unused]] A1<double> eflux_u_ud(1, npnts);
  [[maybe_unused]] A1<double> eflux_v_ud(1, npnts);
  [[maybe_unused]] lg l_mom_gk = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_mom_gk_stable = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] A1<int> start_lev(1, npnts);
  [[maybe_unused]] A1<int> det_lev(1, npnts);
  [[maybe_unused]] int nterm = uninit_value<int>();
  [[maybe_unused]] A1<int> index_nterm(1, npnts);
  [[maybe_unused]] double tempnum = uninit_value<double>();
  [[maybe_unused]] A1<double> scale_f(1, npnts);
  [[maybe_unused]] A1<double> scale_low(1, npnts);
  [[maybe_unused]] A1<double> cape_ts_new(1, npnts);
  [[maybe_unused]] A1<double> relh(1, npnts);
  [[maybe_unused]] A1<double> wls_mean(1, npnts);
  [[maybe_unused]] A1<double> mass_mean(1, npnts);
  [[maybe_unused]] A1<double> dptot(1, npnts);
  [[maybe_unused]] A1<double> deltaktot(1, npnts);
  [[maybe_unused]] int npossdd = uninit_value<int>();
  [[maybe_unused]] int nnodd = uninit_value<int>();
  [[maybe_unused]] A1<int> index_possdd(1, npnts);
  [[maybe_unused]] A1<int> index_nodd(1, npnts);
  [[maybe_unused]] double deltap_cld = uninit_value<double>();
  [[maybe_unused]] A1<int> kterm_mid(1, npnts);
  [[maybe_unused]] int kterm_max = uninit_value<int>();
  [[maybe_unused]] A1<lg> bgmkp1(1, npnts);
  [[maybe_unused]] A1<double> qpkp1(1, npnts);
  [[maybe_unused]] A1<double> qclpkp1(1, npnts);
  [[maybe_unused]] A1<double> qcfpkp1(1, npnts);
  [[maybe_unused]] A1<double> thpkp1(1, npnts);
  [[maybe_unused]] A1<double> qlkp1(1, npnts);
  [[maybe_unused]] A1<double> qfkp1(1, npnts);
  [[maybe_unused]] A1<double> frezkp1(1, npnts);
  [[maybe_unused]] A1<double> watldek(1, npnts);
  [[maybe_unused]] A1<double> watldpk(1, npnts);
  [[maybe_unused]] A1<double> watldekp1(1, npnts);
  [[maybe_unused]] A1<double> watldpkp1(1, npnts);
  [[maybe_unused]] A1<double> thrk(1, npnts);
  [[maybe_unused]] A1<double> qrk(1, npnts);
  [[maybe_unused]] A1<double> deltak(1, npnts);
  [[maybe_unused]] A1<double> flxkp12_t(1, npnts);
  [[maybe_unused]] A1<double> rbuoyk(1, npnts);
  [[maybe_unused]] A1<double> rbuoykp1(1, npnts);
  [[maybe_unused]] A1<double> rbuoyukp1(1, npnts);
  [[maybe_unused]] A1<double> qsat_lcl(1, npnts);
  [[maybe_unused]] A1<double> tnuc_nlcl(1, npnts);
  [[maybe_unused]] int n_mdcld = uninit_value<int>();
  [[maybe_unused]] int n_mdcld_mult = uninit_value<int>();
  [[maybe_unused]] A1<int> dum1(1, npnts);
  [[maybe_unused]] A1<int> dum2(1, npnts);
  [[maybe_unused]] A1<int> mdcldi;
  [[maybe_unused]] A1<int> mdcldi_mult;
  [[maybe_unused]] A1<int> iccb_md_c;
  [[maybe_unused]] A1<int> icct_md_c;
  [[maybe_unused]] A1<int> freeze_lev_md_c;
  [[maybe_unused]] A1<double> cca_2d_md_c;
  [[maybe_unused]] A2<double> cca_md_c;
  [[maybe_unused]] A2<double> ccw_md_c;
  [[maybe_unused]] A2<double> z_theta_md_c;
  [[maybe_unused]] A2<double> z_rho_md_c;
  [[maybe_unused]] A2<double> p_lyr_bnds_md_c;
  [[maybe_unused]] A1<int> iccb_md_mult_c;
  [[maybe_unused]] A1<int> icct_md_mult_c;
  [[maybe_unused]] A1<int> freeze_lev_md_mult_c;
  [[maybe_unused]] A1<double> cca_2d_md_mult_c;
  [[maybe_unused]] A2<double> cca_md_mult_c;
  [[maybe_unused]] A2<double> ccw_md_mult_c;
  [[maybe_unused]] A2<double> z_theta_md_mult_c;
  [[maybe_unused]] A2<double> z_rho_md_mult_c;
  [[maybe_unused]] A2<double> p_lyr_bnds_md_mult_c;
  [[maybe_unused]] int nmid = uninit_value<int>();
  [[maybe_unused]] int nmax_layers = uninit_value<int>();
  [[maybe_unused]] double rh_test = uninit_value<double>();
  [[maybe_unused]] double rh_fac = uninit_value<double>();
  [[maybe_unused]] double cape_ts_min_use = uninit_value<double>();
  [[maybe_unused]] double cape_ts_max_use = uninit_value<double>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int ktra = uninit_value<int>();
  [[maybe_unused]] int kt = uninit_value<int>();
  [[maybe_unused]] int kk = uninit_value<int>();
  [[maybe_unused]] int i_wt = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  error_point = 0;
  { const int _e1 = npnts;
  for (i = 1; i <= _e1; ++i) {
    bconv(i) = false;
    l_mid_all(i) = false;
    blatent(i) = false;
  } }
  if ((mid_cmt_opt == 1)) {
    l_mom_gk = false;
  } else {
    l_mom_gk = l_mom;
  }
  if ((l_mom && (mid_cmt_opt == 2))) {
    l_mom_gk_stable = true;
  } else {
    l_mom_gk_stable = false;
  }
  { const int _e2 = npnts;
  for (i = 1; i <= _e2; ++i) {
    kterm(i) = 0;
    kterm_mid(i) = 0;
    scale_low(i) = 1.0;
  } }
  { const int _e3 = nlev;
  for (k = 1; k <= _e3; ++k) {
    { const int _e4 = npnts;
    for (i = 1; i <= _e4; ++i) {
      qp(i, k) = 0.0;
      thp(i, k) = 0.0;
      qclp(i, k) = 0.0;
      qcfp(i, k) = 0.0;
      flx(i, k) = 0.0;
      precip(i, k) = 0.0;
      ccw(i, k) = 0.0;
    } }
  } }
  if ((md_new_termc == term_undil)) {
    { const int _e5 = nlev;
    for (k = 1; k <= _e5; ++k) {
      { const int _e6 = npnts;
      for (i = 1; i <= _e6; ++i) {
        qu(i, k) = 0.0;
        thu(i, k) = 0.0;
      } }
    } }
  }
  if (l_mom_gk) {
    { const int _e7 = nlev;
    for (k = 1; k <= _e7; ++k) {
      { const int _e8 = npnts;
      for (i = 1; i <= _e8; ++i) {
        up(i, k) = 0.0;
        vp(i, k) = 0.0;
      } }
    } }
  }
  if (l_tracer) {
    { const int _e9 = ntra;
    for (ktra = 1; ktra <= _e9; ++ktra) {
      { const int _e10 = nlev;
      for (k = 1; k <= _e10; ++k) {
        { const int _e11 = npnts;
        for (i = 1; i <= _e11; ++i) {
          trap(i, k, ktra) = 0.0;
        } }
      } }
    } }
  }
  if (wtrac_conv_mod::l_wtrac_conv) throw std::runtime_error("mid_conv_6a: water tracers not ported");
  if (l_wtrac_conv) {
    throw std::runtime_error("mid_conv_6a: lines 878-887 not ported (not run in the BOMEX reference)");
  }
  { const int _e9 = nlev;
  for (k = 1; k <= _e9; ++k) {
    { const int _e10 = npnts;
    for (i = 1; i <= _e10; ++i) {
      dthbydt(i, k) = 0.0;
      dqbydt(i, k) = 0.0;
      dqclbydt(i, k) = 0.0;
      dqcfbydt(i, k) = 0.0;
      dbcfbydt(i, k) = 0.0;
      dcflbydt(i, k) = 0.0;
      dcffbydt(i, k) = 0.0;
      dt_dd(i, k) = 0.0;
      dq_dd(i, k) = 0.0;
      area_ud(i, k) = 0.0;
    } }
  } }
  if (l_mom) {
    { const int _e11 = nlev;
    for (k = 1; k <= _e11; ++k) {
      { const int _e12 = npnts;
      for (i = 1; i <= _e12; ++i) {
        dubydt(i, k) = 0.0;
        dvbydt(i, k) = 0.0;
      } }
    } }
    { const int _e13 = nlev;
    for (k = 1; k <= _e13; ++k) {
      { const int _e14 = npnts;
      for (i = 1; i <= _e14; ++i) {
        uw_mid(i, k) = 0.0;
        vw_mid(i, k) = 0.0;
      } }
    } }
  }
  if (l_tracer) {
    { const int _e18 = ntra;
    for (ktra = 1; ktra <= _e18; ++ktra) {
      { const int _e19 = nlev;
      for (k = 1; k <= _e19; ++k) {
        { const int _e20 = npnts;
        for (i = 1; i <= _e20; ++i) {
          dtrabydt(i, k, ktra) = 0.0;
        } }
      } }
    } }
  }
  if (l_wtrac_conv) {
    throw std::runtime_error("mid_conv_6a: lines 931-939 not ported (not run in the BOMEX reference)");
  }
  if ((flg_up_flx || flg_mf_midlev)) {
    { const int _e15 = nlev;
    for (k = 1; k <= _e15; ++k) {
      { const int _e16 = npnts;
      for (i = 1; i <= _e16; ++i) {
        up_flux(i, k) = 0.0;
      } }
    } }
  }
  if (flg_up_flx_half) {
    { const int _e17 = nlev;
    for (k = 1; k <= _e17; ++k) {
      { const int _e18 = npnts;
      for (i = 1; i <= _e18; ++i) {
        up_flux_half(i, k) = 0.0;
      } }
    } }
  }
  if (flg_dwn_flx) {
    { const int _e19 = nlev;
    for (k = 1; k <= _e19; ++k) {
      { const int _e20 = npnts;
      for (i = 1; i <= _e20; ++i) {
        dwn_flux(i, k) = 0.0;
      } }
    } }
  }
  { const int _e21 = nlev;
  for (k = 1; k <= _e21; ++k) {
    { const int _e22 = npnts;
    for (i = 1; i <= _e22; ++i) {
      entrain_up(i, k) = 0.0;
    } }
  } }
  if (flg_detr_up) {
    { const int _e23 = nlev;
    for (k = 1; k <= _e23; ++k) {
      { const int _e24 = npnts;
      for (i = 1; i <= _e24; ++i) {
        detrain_up(i, k) = 0.0;
      } }
    } }
  }
  if (flg_entr_dwn) {
    { const int _e25 = nlev;
    for (k = 1; k <= _e25; ++k) {
      { const int _e26 = npnts;
      for (i = 1; i <= _e26; ++i) {
        entrain_dwn(i, k) = 0.0;
      } }
    } }
  }
  if (flg_detr_dwn) {
    { const int _e27 = nlev;
    for (k = 1; k <= _e27; ++k) {
      { const int _e28 = npnts;
      for (i = 1; i <= _e28; ++i) {
        detrain_dwn(i, k) = 0.0;
      } }
    } }
  }
  { const int _e29 = npnts;
  for (i = 1; i <= _e29; ++i) {
    iccb(i) = 0;
    icct(i) = 0;
    tcw(i) = 0.0;
    cclwp(i) = 0.0;
    lcca(i) = 0.0;
    lctop(i) = 0;
    lcbase(i) = 0;
  } }
  { const int _e30 = n_cca_lev;
  for (k = 1; k <= _e30; ++k) {
    { const int _e31 = npnts;
    for (i = 1; i <= _e31; ++i) {
      cca(i, k) = 0.0;
    } }
  } }
  { const int _e32 = npnts;
  for (i = 1; i <= _e32; ++i) {
    flx_init(i) = 0.0;
    flx_init_new(i) = 0.0;
    cape(i) = 0.0;
    fcape(i) = 0.0;
    cape_out(i) = 0.0;
    dcpbydt(i) = 0.0;
    max_cfl(i) = 0.0;
    det_lev(i) = 0;
    relh(i) = 0.0;
    dptot(i) = 0.0;
    deltaktot(i) = 0.0;
    cfl_limited(i) = 0.0;
    eflux_u_ud(i) = 0.0;
    eflux_v_ud(i) = 0.0;
    rain(i) = 0.0;
    snow(i) = 0.0;
    qsat_lcl(i) = q(i, 1);
    entrain_coef(i) = (-99.0);
    wsc_o_mb(i) = 0.0;
  } }
  if (l_wtrac_conv) {
    throw std::runtime_error("mid_conv_6a: lines 1060-1065 not ported (not run in the BOMEX reference)");
  }
  if ((cape_ts_min < timestep)) {
    cape_ts_min_use = timestep;
  } else {
    cape_ts_min_use = cape_ts_min;
  }
  if ((cape_ts_max < timestep)) {
    cape_ts_max_use = timestep;
  } else {
    cape_ts_max_use = cape_ts_max;
  }
  flag_wet(npnts, npnts, nlev, ptr(th), ptr(exner_layer_centres), &bwater(1, 2));
  { const int _e33 = npnts;
  for (i = 1; i <= _e33; ++i) {
    bwater(i, 1) = ((th(i, 1) * exner_layer_centres(i, 1)) > tice);
  } }
  if (l_prog_pert) {
    throw std::runtime_error("mid_conv_6a: lines 1097-1106 not ported (not run in the BOMEX reference)");
  } else {
    { const int _e34 = (nlev - 1);
    for (k = 1; k <= _e34; ++k) {
      { const int _e35 = npnts;
      for (i = 1; i <= _e35; ++i) {
        pert_scale(i, k) = 1.0;
      } }
    } }
  }
  { const auto _c36 = md_pert_opt;
  if (_c36 == md_pert_orig) {
    throw std::runtime_error("mid_conv_6a: lines 1123-1132 not ported (not run in the BOMEX reference)");
  }
  else if (_c36 == md_pert_efrac) {
    { const int _e37 = (nlev - 1);
    for (k = 1; k <= _e37; ++k) {
      { const int _e38 = npnts;
      for (i = 1; i <= _e38; ++i) {
        dpmin(i) = fmin2(((((p_layer_centres(i, k) - p_layer_centres(i, (k + 1)))) / 5000.0)), 1.0);
        xsbmin_v(i, k) = ((pert_scale(i, k) * dpmin(i)) * thpixs_mid);
        if (bwater(i, k)) {
          el = lc;
        } else {
          el = ls;
        }
        denom = (1.0 / (((el * ((1.0 - efrac))) + ((((efrac * c_virtual) * cp) * th(i, k)) * exner_layer_centres(i, k)))));
        qpixs_v(i, k) = ((((efrac * cp) * exner_layer_centres(i, k)) * xsbmin_v(i, k)) * denom);
        qpixs_v(i, k) = fmax2(fmin2(fmin2(fmin2(qpixs_v(i, k), (qse(i, k) - q(i, k))), (0.2 * qse(i, k))), (0.8 * q(i, k))), 0.0);
        thpixs_v(i, k) = (xsbmin_v(i, k) - ((c_virtual * th(i, k)) * qpixs_v(i, k)));
      } }
    } }
  }
  else if (_c36 == md_pert_bowen) {
    { const int _e39 = (nlev - 1);
    for (k = 1; k <= _e39; ++k) {
      throw std::runtime_error("mid_conv_6a: lines 1174-1219 not ported (not run in the BOMEX reference)");
    } }
  }
  }
  if (l_wtrac_conv) {
    throw std::runtime_error("mid_conv_6a: lines 1225-1235 not ported (not run in the BOMEX reference)");
  }
  if ((((cnv_cold_pools > ccp_off)) && l_ccp_parcel_md)) {
    throw std::runtime_error("mid_conv_6a: lines 1242-1247 not ported (not run in the BOMEX reference)");
  }
  { const int _e40 = (nlev - 1);
  for (k = 1; k <= _e40; ++k) {
    { const int _e41 = npnts;
    for (i = 1; i <= _e41; ++i) {
      bterm(i) = false;
    } }
    { const int _e42 = npnts;
    for (i = 1; i <= _e42; ++i) {
      rhum(i) = (q(i, k) / qse(i, k));
    } }
    if ((k == 1)) {
      { const int _e43 = npnts;
      for (i = 1; i <= _e43; ++i) {
        zkm1(i) = 0.0;
      } }
    } else {
      { const int _e44 = npnts;
      for (i = 1; i <= _e44; ++i) {
        zkm1(i) = z_theta(i, (k - 1));
      } }
    }
    { const int _e45 = npnts;
    for (i = 1; i <= _e45; ++i) {
      if ((!bconv(i))) {
        bgmk(i) = false;
        depth(i) = 0.0;
        thpi = (th(i, k) + thpixs_v(i, k));
        thp(i, k) = thpi;
        qpi = (q(i, k) + qpixs_v(i, k));
        qp(i, k) = qpi;
        start_lev(i) = k;
        if ((md_new_termc == term_undil)) {
          thu(i, k) = thpi;
          qu(i, k) = qpi;
        }
        if (l_q_interact) {
          qclp(i, k) = qcl(i, k);
          qcfp(i, k) = qcf(i, k);
        }
        if (l_mom_gk) {
          up(i, k) = u(i, k);
          vp(i, k) = v(i, k);
        }
      }
    } }
    if (l_tracer) {
      { const int _e52 = ntra;
      for (ktra = 1; ktra <= _e52; ++ktra) {
        { const int _e53 = npnts;
        for (i = 1; i <= _e53; ++i) {
          if ((!bconv(i))) {
            trap(i, k, ktra) = tracer(i, k, ktra);
          }
        } }
      } }
    }
    if (l_wtrac_conv) {
      throw std::runtime_error("mid_conv_6a: lines 1321-1333 not ported (not run in the BOMEX reference)");
    }
    { const int _e46 = npnts;
    for (i = 1; i <= _e46; ++i) {
      binit(i) = false;
    } }
    layer_cn_6a(k, npnts, nlev, ptr(ntml), ptr(ntpar), ptr(start_lev), ptr(exner_layer_centres), ptr(p_layer_boundaries), ptr(p_layer_centres), ptr(z_rho), ptr(conv_prog_precip), ptr(recip_pstar), ptr(entrain_coef), ptr(rhum), ptr(ccp_strength), &z_theta(1, k), &z_rho(1, (k + 1)), &z_theta(1, (k + 1)), ptr(wsc_o_mb), ptr(qsat_lcl), ptr(w_max), midlevel, ptr(bconv), ptr(pk), ptr(pkp1), ptr(exk), ptr(exkp1), ptr(delpk), ptr(delpkp12), ptr(delpkp1), ptr(delp_uv_k), ptr(delp_uv_kp1), ptr(ekp14), ptr(ekp34), ptr(amdetk));
    { const int _e47 = npnts;
    for (i = 1; i <= _e47; ++i) {
      flxmax(i) = (delpk(i) / ((((1.0 + ekp14(i))) * timestep)));
      eminds(i) = ((mparb * delpkp12(i)) * recip_pstar(i));
    } }
    { const int _e48 = npnts;
    for (i = 1; i <= _e48; ++i) {
      bcposs(i) = (bconv(i) || ((((k >= midtrig(i)) && (p_layer_centres(i, k) > mid_cnv_pmin)) && (((((th(i, k) * ((1.0 + (c_virtual * q(i, k))))) + delthst) + ((fmax2(0.0, ((q(i, k) - qse(i, (k + 1))))) * lc) / ((cp * exkp1(i))))) > (th(i, (k + 1)) * ((1.0 + (c_virtual * q(i, (k + 1)))))))))));
    } }
    ncposs = 0;
    { const int _e49 = npnts;
    for (i = 1; i <= _e49; ++i) {
      if (bcposs(i)) {
        ncposs = (ncposs + 1);
        index1(ncposs) = i;
      }
    } }
    if ((ncposs > 0)) {
      lift_par_6a(k, npnts, n_wtrac, &th(1, k), &th(1, (k + 1)), &q(1, k), &q(1, (k + 1)), &qcl(1, k), &qcf(1, k), &qcl(1, (k + 1)), &qcf(1, (k + 1)), &pkp1(1), &exkp1(1), &thp(1, k), &qp(1, k), &qclp(1, k), &qcfp(1, k), &ekp14(1), &ekp34(1), l_q_interact, &bwater(1, (k + 1)), nullptr, nullptr, ptr(bgmkp1), ptr(thpkp1), ptr(qpkp1), ptr(qclpkp1), ptr(qcfpkp1), ptr(qlkp1), ptr(qfkp1), ptr(frezkp1), ptr(index1), ncposs);
      water_loading(npnts, &qcl(1, k), &qcf(1, k), &qclp(1, k), &qcfp(1, k), ptr(watldek), ptr(watldpk), ptr(index1), ncposs);
      water_loading(npnts, &qcl(1, (k + 1)), &qcf(1, k), ptr(qclpkp1), ptr(qcfpkp1), ptr(watldekp1), ptr(watldpkp1), ptr(index1), ncposs);
      if ((md_new_termc == term_undil)) {
        lift_undil_par_6a(npnts, &pkp1(1), &exkp1(1), &thu(1, k), &qu(1, k), &frezkp1(1), &bwater(1, (k + 1)), &thu(1, (k + 1)), &qu(1, (k + 1)), ptr(index1), ncposs);
      }
      { const int _e50 = ncposs;
      for (i = 1; i <= _e50; ++i) {
        rbuoyk(index1(i)) = ((thp(index1(i), k) * (((1.0 + (c_virtual * qp(index1(i), k))) - watldpk(index1(i))))) - (th(index1(i), k) * (((1.0 + (c_virtual * q(index1(i), k))) - watldek(index1(i))))));
        rbuoykp1(index1(i)) = ((thpkp1(index1(i)) * (((1.0 + (c_virtual * qpkp1(index1(i)))) - watldpkp1(index1(i))))) - (th(index1(i), (k + 1)) * (((1.0 + (c_virtual * q(index1(i), (k + 1)))) - watldekp1(index1(i))))));
        if ((md_new_termc == term_undil)) {
          rbuoyukp1(index1(i)) = ((thu(index1(i), (k + 1)) * (((1.0 + (c_virtual * qu(index1(i), (k + 1)))) - watldpkp1(index1(i))))) - (th(index1(i), (k + 1)) * (((1.0 + (c_virtual * q(index1(i), (k + 1)))) - watldekp1(index1(i))))));
        }
      } }
      { const int _e51 = ncposs;
      for (i = 1; i <= _e51; ++i) {
        if (((((k >= midtrig(index1(i))) && (k > det_lev(index1(i)))) && (!bconv(index1(i)))) && (rbuoykp1(index1(i)) > ((eminds(index1(i)) + xsbmin))))) {
          start_lev(index1(i)) = k;
          bconv(index1(i)) = true;
          binit(index1(i)) = true;
          flx(index1(i), k) = ((1.0e-3 * pstar(index1(i))) * ((d_mid + ((c_mid * pstar(index1(i))) * ((((rbuoykp1(index1(i)) - xsbmin)) / delpkp12(index1(i))))))));
          if ((flx(index1(i), k) > flxmax(index1(i)))) {
            flx(index1(i), k) = flxmax(index1(i));
          }
          dthbydt(index1(i), k) = (dthbydt(index1(i), k) - ((flx(index1(i), k) / delpk(index1(i))) * ((thp(index1(i), k) - th(index1(i), k)))));
          dqbydt(index1(i), k) = (dqbydt(index1(i), k) - ((flx(index1(i), k) / delpk(index1(i))) * ((qp(index1(i), k) - q(index1(i), k)))));
          if (l_wtrac_conv) {
            throw std::runtime_error("mid_conv_6a: lines 1515-1520 not ported (not run in the BOMEX reference)");
          }
          flx_init(index1(i)) = flx(index1(i), k);
          flxmax_init(index1(i)) = flxmax(index1(i));
          if (l_progn_tnuc) {
            tnuc_nlcl(index1(i)) = tnuc_new(index1(i), k);
          }
        }
      } }
    }
    nconv = 0;
    { const int _e52 = ncposs;
    for (i = 1; i <= _e52; ++i) {
      if (bconv(index1(i))) {
        nconv = (nconv + 1);
        index2(nconv) = index1(i);
      }
    } }
    if ((nconv > 0)) {
      convec2_6a(k, npnts, npnts, nlev, ntra, n_wtrac, trlev, md_on, md_new_termc, ptr(start_lev), timestep, ptr(pk), ptr(pkp1), ptr(delpk), ptr(delpkp1), ptr(delp_uv_k), ptr(delp_uv_kp1), ptr(exk), ptr(exkp1), &th(1, k), &th(1, (k + 1)), &q(1, k), &q(1, (k + 1)), &qcl(1, k), &qcl(1, (k + 1)), &qcf(1, k), &qcf(1, (k + 1)), &qse(1, k), &qse(1, (k + 1)), &cf_liquid(1, k), &cf_liquid(1, (k + 1)), &cf_frozen(1, k), &cf_frozen(1, (k + 1)), &thp(1, k), &qp(1, k), &qclp(1, k), &qcfp(1, k), ptr(rbuoyk), ptr(rbuoykp1), ptr(rbuoyukp1), ptr(watldek), ptr(watldekp1), ptr(watldpk), ptr(watldpkp1), ptr(qlkp1), ptr(qfkp1), ptr(frezkp1), ptr(ekp14), ptr(ekp34), ptr(amdetk), &flx(1, k), ptr(flx_init), &u(1, k), &u(1, (k + 1)), &v(1, k), &v(1, (k + 1)), &up(1, k), &vp(1, k), ptr(tracer), &z_theta(1, k), &z_rho(1, (k + 1)), &z_theta(1, (k + 1)), l_q_interact, l_mom_gk, l_mom_gk_stable, l_tracer, ptr(bgmk), ptr(bgmkp1), &bwater(1, k), &bwater(1, (k + 1)), ptr(binit), ptr(bland), ptr(lcbase), ptr(lctop), ptr(thpkp1), ptr(qpkp1), ptr(qclpkp1), ptr(qcfpkp1), &dthbydt(1, k), &dqbydt(1, k), &dqclbydt(1, k), &dqcfbydt(1, k), ptr(tcw), ptr(depth), ptr(cclwp), ptr(lcca), ptr(cape), ptr(fcape), ptr(dcpbydt), ptr(relh), ptr(dptot), ptr(deltaktot), ptr(max_cfl), ptr(eflux_u_ud), ptr(eflux_v_ud), &dubydt(1, k), &dvbydt(1, k), ptr(dtrabydt), ptr(trap), nullptr, nullptr, &w2p(1, k), ptr(bterm), ptr(blatent), &xsbmin_v(1, k), ptr(iccb), ptr(icct), &dcflbydt(1, k), &dcffbydt(1, k), &dbcfbydt(1, k), &dthbydt(1, (k + 1)), &dqbydt(1, (k + 1)), &dqclbydt(1, (k + 1)), &dqcfbydt(1, (k + 1)), &dcflbydt(1, (k + 1)), &dcffbydt(1, (k + 1)), &dbcfbydt(1, (k + 1)), &precip(1, (k + 1)), ptr(thrk), ptr(qrk), ptr(deltak), ptr(flxkp12_t), &flx(1, (k + 1)), ptr(cca_2d), &ccw(1, (k + 1)), &up(1, (k + 1)), &vp(1, (k + 1)), &dubydt(1, (k + 1)), &dvbydt(1, (k + 1)), &w2p(1, (k + 1)), ptr(tnuc_nlcl), ptr(index2), nconv);
    }
    { const int _e53 = npnts;
    for (i = 1; i <= _e53; ++i) {
      depth(i) = 0.0;
      bgmk(i) = false;
    } }
    if ((nconv > 0)) {
      { const int _e54 = nconv;
      for (i = 1; i <= _e54; ++i) {
        j = index2(i);
        bgmk(j) = bgmkp1(j);
      } }
      { const int _e55 = nconv;
      for (i = 1; i <= _e55; ++i) {
        j = index2(i);
        thp(j, (k + 1)) = thpkp1(j);
        qp(j, (k + 1)) = qpkp1(j);
        qclp(j, (k + 1)) = qclpkp1(j);
        qcfp(j, (k + 1)) = qcfpkp1(j);
      } }
    }
    if (l_scm_convss_dg) {
      throw std::runtime_error("mid_conv_6a: lines 1657-1701 not ported (not run in the BOMEX reference)");
    }
    nterm = 0;
    { const int _e56 = npnts;
    for (i = 1; i <= _e56; ++i) {
      if (bterm(i)) {
        nterm = (nterm + 1);
        index_nterm(nterm) = i;
      }
    } }
    if ((l_fcape && (nterm > 0))) {
      { const int _e57 = nterm;
      for (j = 1; j <= _e57; ++j) {
        i = index_nterm(j);
        cape(i) = (fcape(i) / deltaktot(i));
      } }
    }
    if ((nterm > 0)) {
      { const auto _c58 = cldbase_opt_md;
      if (_c58 == 0) {
        throw std::runtime_error("mid_conv_6a: lines 1738-1745 not ported (not run in the BOMEX reference)");
      }
      else if (_c58 == 1) {
        throw std::runtime_error("mid_conv_6a: lines 1753-1770 not ported (not run in the BOMEX reference)");
      }
      else if (_c58 == 2) {
        { const int _e59 = nterm;
        for (j = 1; j <= _e59; ++j) {
          i = index_nterm(j);
          if ((dcpbydt(i) > 0.0)) {
            cape_ts_new(i) = cape_timescale;
          }
        } }
      }
      else if (_c58 == 3) {
        throw std::runtime_error("mid_conv_6a: lines 1788-1806 not ported (not run in the BOMEX reference)");
      }
      else if (_c58 == 4) {
        throw std::runtime_error("mid_conv_6a: lines 1811-1837 not ported (not run in the BOMEX reference)");
      }
      else if (_c58 == 5) {
        throw std::runtime_error("mid_conv_6a: lines 1842-1873 not ported (not run in the BOMEX reference)");
      }
      else if (_c58 == 6) {
        throw std::runtime_error("mid_conv_6a: lines 1879-1907 not ported (not run in the BOMEX reference)");
      }
      else if (_c58 == 7) {
        { const int _e60 = nterm;
        for (j = 1; j <= _e60; ++j) {
          throw std::runtime_error("mid_conv_6a: lines 1914-1932 not ported (not run in the BOMEX reference)");
        } }
      }
      }
      { const int _e61 = nterm;
      for (j = 1; j <= _e61; ++j) {
        i = index_nterm(j);
        if ((dcpbydt(i) > 0.0)) {
          flx_init_new(i) = ((flx_init(i) * cape(i)) / ((cape_ts_new(i) * dcpbydt(i))));
          if ((flx_init_new(i) > flxmax_init(i))) {
            flx_init_new(i) = flxmax_init(i);
          }
          max_cfl(i) = ((max_cfl(i) * flx_init_new(i)) / flx_init(i));
        } else {
          flx_init_new(i) = 0.0;
        }
      } }
      if (l_conv_prog_flx) {
        throw std::runtime_error("mid_conv_6a: lines 1962-1994 not ported (not run in the BOMEX reference)");
      }
      { const int _e62 = nterm;
      for (j = 1; j <= _e62; ++j) {
        i = index_nterm(j);
        max_cfl(i) = (max_cfl(i) * timestep);
        if ((max_cfl(i) > cfl_limit)) {
          flx_init_new(i) = ((flx_init_new(i) * cfl_limit) / max_cfl(i));
          cfl_limited(i) = 1.0;
        } else {
          flx_init_new(i) = flx_init_new(i);
        }
        if ((flx_init_new(i) > flxmax_init(i))) {
          flx_init_new(i) = flxmax_init(i);
        }
        max_cfl(i) = 0.0;
        if ((flx_init_new(i) > 0.0)) {
          scale_f(i) = (flx_init_new(i) / flx_init(i));
          cca_2d(i) = (cca_2d(i) + (0.06 * std::log(scale_f(i))));
          cca_2d(i) = fmax2(2.0e-5, cca_2d(i));
          if ((cca_2d(i) > 1.0)) {
            cca_2d(i) = 1.0;
          }
        }
      } }
      if (l_scm_convss_dg) {
        throw std::runtime_error("mid_conv_6a: lines 2041-2065 not ported (not run in the BOMEX reference)");
      }
      { const int _e63 = nterm;
      for (j = 1; j <= _e63; ++j) {
        i = index_nterm(j);
        if (((((flx_init_new(i) <= minflx)) || ((((icct(i) - iccb(i))) <= 3))) || ((!blatent(i))))) {
          flx_init(i) = 0.0;
          flx_init_new(i) = 0.0;
          scale_f(i) = 0.0;
          cca_2d(i) = 0.0;
          iccb(i) = 0;
          icct(i) = 0;
          tcw(i) = 0.0;
          cclwp(i) = 0.0;
          lcca(i) = 0.0;
          lctop(i) = 0;
          lcbase(i) = 0;
          kterm_mid(i) = 0;
          kterm(i) = 0;
          det_lev(i) = 0;
        } else {
          l_mid_all(i) = true;
          kterm_mid(i) = k;
          kterm(i) = k;
          det_lev(i) = (k + 1);
          if ((scale_low(i) == 1.0)) {
            scale_low(i) = scale_f(i);
          }
        }
      } }
      { const int _e64 = (k + 1);
      for (kt = 1; kt <= _e64; ++kt) {
        { const int _e65 = nterm;
        for (j = 1; j <= _e65; ++j) {
          i = index_nterm(j);
          if ((kt >= start_lev(i))) {
            dthbydt(i, kt) = (dthbydt(i, kt) * scale_f(i));
            dqbydt(i, kt) = (dqbydt(i, kt) * scale_f(i));
            dqclbydt(i, kt) = (dqclbydt(i, kt) * scale_f(i));
            dqcfbydt(i, kt) = (dqcfbydt(i, kt) * scale_f(i));
            dcflbydt(i, kt) = (dcflbydt(i, kt) * scale_f(i));
            dcffbydt(i, kt) = (dcffbydt(i, kt) * scale_f(i));
            dbcfbydt(i, kt) = (dbcfbydt(i, kt) * scale_f(i));
            if (l_mom_gk) {
              dubydt(i, kt) = (dubydt(i, kt) * scale_f(i));
              dvbydt(i, kt) = (dvbydt(i, kt) * scale_f(i));
            }
            flx(i, kt) = (flx(i, kt) * scale_f(i));
            precip(i, kt) = (precip(i, kt) * scale_f(i));
          }
        } }
      } }
      if (l_tracer) {
        { const int _e74 = ntra;
        for (ktra = 1; ktra <= _e74; ++ktra) {
          { const int _e75 = (k + 1);
          for (kt = 2; kt <= _e75; ++kt) {
            { const int _e76 = nterm;
            for (j = 1; j <= _e76; ++j) {
              i = index_nterm(j);
              if ((kt >= start_lev(i))) {
                dtrabydt(i, kt, ktra) = (dtrabydt(i, kt, ktra) * scale_f(i));
              }
            } }
          } }
        } }
      }
      if (l_wtrac_conv) {
        throw std::runtime_error("mid_conv_6a: lines 2146-2163 not ported (not run in the BOMEX reference)");
      }
      if (l_conv_prog_flx) {
        throw std::runtime_error("mid_conv_6a: lines 2169-2179 not ported (not run in the BOMEX reference)");
      }
      if (l_eman_dd) {
        throw std::runtime_error("mid_conv_6a: lines 2192-2195 not ported (not run in the BOMEX reference)");
      } else {
        npossdd = 0;
        nnodd = 0;
        { const int _e66 = nterm;
        for (j = 1; j <= _e66; ++j) {
          i = index_nterm(j);
          tempnum = 0.0;
          if ((iccb(i) > 0)) {
            deltap_cld = (p_layer_centres(i, iccb(i)) - p_layer_centres(i, k));
            { const int _e67 = (k + 1);
            for (kt = iccb(i); kt <= _e67; ++kt) {
              tempnum = (tempnum + precip(i, kt));
            } }
          } else {
            deltap_cld = 0.0;
          }
          if ((((deltap_cld > 15000.0) && bgmk(i)) && (tempnum > 1e-12))) {
            npossdd = (npossdd + 1);
            index_possdd(npossdd) = i;
          } else {
            nnodd = (nnodd + 1);
            index_nodd(nnodd) = i;
          }
        } }
        if ((npossdd > 0)) {
          dd_call_6a(npnts, npossdd, k, nlev, trlev, ntra, n_wtrac, ptr(iccb), ptr(icct), ptr(index_possdd), l_tracer, &bwater(1, 2), ptr(exner_layer_centres), ptr(exner_layer_boundaries), ptr(p_layer_centres), ptr(p_layer_boundaries), ptr(pstar), ptr(recip_pstar), timestep, ptr(cca_2d), &thp(1, 1), &qp(1, 1), &th(1, 1), &q(1, 1), ptr(qse), ptr(trap), ptr(tracer), &flx(1, 1), &precip(1, 1), &dthbydt(1, 1), &dqbydt(1, 1), ptr(dtrabydt), ptr(rain), ptr(snow), ptr(rain_3d), ptr(snow_3d), nullptr, nullptr, ptr(dwn_flux), ptr(entrain_dwn), ptr(detrain_dwn), ptr(dt_dd), ptr(dq_dd));
        }
        if ((nnodd > 0)) {
          evap_bcb_nodd_6a(npnts, nnodd, n_wtrac, k, ptr(iccb), ptr(index_nodd), &bwater(1, 2), timestep, ptr(p_layer_centres), ptr(p_layer_boundaries), ptr(exner_layer_centres), ptr(th), ptr(q), ptr(qse), ptr(cca_2d), ptr(precip), ptr(dthbydt), ptr(dqbydt), ptr(rain), ptr(snow), ptr(rain_3d), ptr(snow_3d), ptr(dt_dd), ptr(dq_dd), nullptr, nullptr);
        }
      }
      { const int _e68 = nterm;
      for (j = 1; j <= _e68; ++j) {
        i = index_nterm(j);
        cape_out(i) = cape(i);
        dcpbydt(i) = 0.0;
        cape(i) = 0.0;
        bconv(i) = false;
        bterm(i) = false;
        start_lev(i) = 0;
        relh(i) = 0.0;
        dptot(i) = 0.0;
        bgmk(i) = false;
        blatent(i) = false;
      } }
    }
    if ((flg_entr_up || (mid_cmt_opt == 1))) {
      { const int _e69 = nconv;
      for (i = 1; i <= _e69; ++i) {
        j = index2(i);
        entrain_up(j, k) = ((((1.0 - deltak(j))) * ((1.0 - amdetk(j)))) * ((ekp14(j) + (ekp34(j) * ((1.0 + ekp14(j)))))));
      } }
    }
    if (flg_detr_up) {
      { const int _e70 = nconv;
      for (i = 1; i <= _e70; ++i) {
        j = index2(i);
        detrain_up(j, k) = (-((amdetk(j) + (deltak(j) * ((1.0 - amdetk(j)))))));
      } }
    }
    if (flg_up_flx_half) {
      { const int _e71 = nconv;
      for (i = 1; i <= _e71; ++i) {
        j = index2(i);
        up_flux_half(j, k) = ((((1.0 - deltak(j))) * ((1.0 - amdetk(j)))) * ((1.0 + ekp14(j))));
      } }
    }
  } }
  if (l_wtrac_conv) {
  }
  if (wtrac_conv_mod::l_wtrac_conv) throw std::runtime_error("mid_conv_6a: water tracers not ported");
  if (l_scm_convss_dg) {
    throw std::runtime_error("mid_conv_6a: lines 2347-2362 not ported (not run in the BOMEX reference)");
  }
  if ((flg_up_flx || flg_mf_midlev)) {
    { const int _e72 = nlev;
    for (k = 1; k <= _e72; ++k) {
      { const int _e73 = npnts;
      for (i = 1; i <= _e73; ++i) {
        up_flux(i, k) = flx(i, k);
      } }
    } }
  }
  if (flg_up_flx_half) {
    { const int _e74 = nlev;
    for (k = 1; k <= _e74; ++k) {
      { const int _e75 = npnts;
      for (i = 1; i <= _e75; ++i) {
        up_flux_half(i, k) = (up_flux_half(i, k) * flx(i, k));
      } }
    } }
  }
  if (flg_entr_up) {
    { const int _e76 = nlev;
    for (k = 1; k <= _e76; ++k) {
      { const int _e77 = npnts;
      for (i = 1; i <= _e77; ++i) {
        entrain_up(i, k) = (entrain_up(i, k) * flx(i, k));
      } }
    } }
  }
  if (flg_detr_up) {
    { const int _e78 = nlev;
    for (k = 1; k <= _e78; ++k) {
      { const int _e79 = npnts;
      for (i = 1; i <= _e79; ++i) {
        detrain_up(i, k) = (detrain_up(i, k) * flx(i, k));
      } }
    } }
  }
  if (flg_area_ud) {
    { const int _e80 = nlev;
    for (k = 1; k <= _e80; ++k) {
      { const int _e81 = npnts;
      for (i = 1; i <= _e81; ++i) {
        if ((flx(i, k) > 0.0)) {
          if ((w2p(i, k) > 0.0)) {
            area_ud(i, k) = (flx(i, k) / (((g * std::sqrt(w2p(i, k))) * rho_theta(i, k))));
          } else {
            throw std::runtime_error("mid_conv_6a: lines 2415-2417 not ported (not run in the BOMEX reference)");
          }
        }
      } }
    } }
  }
  { const int _e82 = npnts;
  for (i = 1; i <= _e82; ++i) {
    if (((kterm_mid(i) == (nlev - 1)) && l_mid_all(i))) {
      throw std::runtime_error("mid_conv_6a: lines 2428-2452 not ported (not run in the BOMEX reference)");
    }
  } }
  { const int _e83 = npnts;
  for (i = 1; i <= _e83; ++i) {
    if ((cca_2d(i) > 0.0)) {
      cca_2d(i) = fmax2(2.0e-5, cca_2d(i));
      if ((cca_2d(i) > 1.0)) {
        cca_2d(i) = 1.0;
      }
    }
  } }
  nmid = 0;
  { const int _e84 = npnts;
  for (i = 1; i <= _e84; ++i) {
    if (l_mid_all(i)) {
      nmid = (nmid + 1);
      index1(nmid) = i;
    }
  } }
  if (l_eman_dd) {
    throw std::runtime_error("mid_conv_6a: lines 2495-2516 not ported (not run in the BOMEX reference)");
  }
  if ((l_mom && (mid_cmt_opt == 1))) {
    throw std::runtime_error("mid_conv_6a: lines 2532-2545 not ported (not run in the BOMEX reference)");
  }
  if ((l_mom && l_cmt_heating)) {
    cmt_heating(npnts, nlev, ptr(z_theta), ptr(z_rho), ptr(exner_layer_centres), ptr(u), ptr(v), ptr(dubydt), ptr(dvbydt), ptr(dthbydt));
  }
  if ((nmid > 0)) {
    if (l_cv_conserve_check) {
      cor_engy_6a(npnts, nmid, nlev, n_wtrac, ptr(index1), timestep, ptr(p_layer_boundaries), ptr(exner_layer_centres), ptr(exner_rho), ptr(r_theta), ptr(r_rho), ptr(rho_dry), ptr(r2rho), ptr(rho_theta), ptr(rho_dry_theta), ptr(dr_across_rh), ptr(dubydt), ptr(dvbydt), ptr(dqclbydt), ptr(dqcfbydt), ptr(rain), ptr(snow), ptr(q), ptr(qcl), ptr(qcf), ptr(u), ptr(v), ptr(dthbydt), ptr(dqbydt), nullptr);
    }
    correct_small_q_conv(nmid, npnts, nlev, n_wtrac, ptr(index1), timestep, qmin, ptr(r2rho_th), ptr(dr_across_th), ptr(q), std::string("water"), std::string("Mid-level"), ptr(dqbydt), nullptr);
    if (l_wtrac_conv) {
      throw std::runtime_error("mid_conv_6a: lines 2593-2599 not ported (not run in the BOMEX reference)");
    }
  }
  n_mdcld = 0;
  n_mdcld_mult = 0;
  { const int _e85 = npnts;
  for (i = 1; i <= _e85; ++i) {
    if (((l_mid_all(i)) && ((lcbase(i) != 0)))) {
      if ((lcbase(i) != iccb(i))) {
        n_mdcld_mult = (n_mdcld_mult + 1);
        dum2(n_mdcld_mult) = i;
      } else if ((lcbase(i) == iccb(i))) {
        n_mdcld = (n_mdcld + 1);
        dum1(n_mdcld) = i;
      }
    }
  } }
  { const auto _c86 = cca2d_md_opt;
  if (_c86 == srf_precip) {
    throw std::runtime_error("mid_conv_6a: lines 2636-2674 not ported (not run in the BOMEX reference)");
  }
  else if (_c86 == avg_mass_flux) {
    { const int _e87 = npnts;
    for (i = 1; i <= _e87; ++i) {
      flxbyrho_int(i) = 0.0;
      tot_mass_mean(i) = 0.0;
    } }
    { const int _e88 = nlev;
    for (k = 1; k <= _e88; ++k) {
      { const int _e89 = npnts;
      for (i = 1; i <= _e89; ++i) {
        if ((flx(i, k) > 0.0)) {
          flxbyrho_int(i) = (flxbyrho_int(i) + ((flx(i, k) / g) * dr_across_th(i, k)));
          tot_mass_mean(i) = (tot_mass_mean(i) + (rho_theta(i, k) * dr_across_th(i, k)));
        }
      } }
    } }
    { const int _e90 = npnts;
    for (i = 1; i <= _e90; ++i) {
      if ((iccb(i) > 0)) {
        cca_2d(i) = (flxbyrho_int(i) / ((w_cca * tot_mass_mean(i))));
        cca_2d(i) = fmax2(fmin2(cca_2d(i), 1.0), 0.0);
        lcca(i) = cca_2d(i);
      }
    } }
  }
  else if (_c86 == total_condensed_water) {
  }
  }
  if ((n_mdcld > 0)) {
    mdcldi = A1<int>(1, n_mdcld);
    iccb_md_c = A1<int>(1, n_mdcld);
    icct_md_c = A1<int>(1, n_mdcld);
    freeze_lev_md_c = A1<int>(1, n_mdcld);
    cca_2d_md_c = A1<double>(1, n_mdcld);
    cca_md_c = A2<double>(1, n_mdcld, 1, n_cca_lev);
    ccw_md_c = A2<double>(1, n_mdcld, 1, nlev);
    z_theta_md_c = A2<double>(1, n_mdcld, 1, nlev);
    z_rho_md_c = A2<double>(1, n_mdcld, 1, nlev);
    p_lyr_bnds_md_c = A2<double>(1, n_mdcld, 0, nlev);
    { const int _e91 = n_mdcld;
    for (i = 1; i <= _e91; ++i) {
      mdcldi(i) = dum1(i);
      iccb_md_c(i) = iccb(mdcldi(i));
      icct_md_c(i) = icct(mdcldi(i));
      cca_2d_md_c(i) = cca_2d(mdcldi(i));
      freeze_lev_md_c(i) = freeze_lev(mdcldi(i));
    } }
    { const int _e92 = nlev;
    for (k = 1; k <= _e92; ++k) {
      { const int _e93 = n_mdcld;
      for (i = 1; i <= _e93; ++i) {
        ccw_md_c(i, k) = ccw(mdcldi(i), k);
        z_theta_md_c(i, k) = z_theta(mdcldi(i), k);
        z_rho_md_c(i, k) = z_rho(mdcldi(i), k);
        p_lyr_bnds_md_c(i, k) = p_layer_boundaries(mdcldi(i), k);
      } }
    } }
    { const int _e94 = n_mdcld;
    for (i = 1; i <= _e94; ++i) {
      p_lyr_bnds_md_c(i, 0) = p_layer_boundaries(mdcldi(i), 0);
    } }
    { const int _e95 = n_cca_lev;
    for (k = 1; k <= _e95; ++k) {
      { const int _e96 = n_mdcld;
      for (i = 1; i <= _e96; ++i) {
        cca_md_c(i, k) = 0.0;
      } }
    } }
    if (l_anvil) {
      calc_3d_cca(n_mdcld, n_mdcld, nlev, n_cca_lev, nbl, ptr(iccb_md_c), ptr(icct_md_c), ptr(p_lyr_bnds_md_c), ptr(freeze_lev_md_c), ptr(cca_2d_md_c), ptr(cca_md_c), ptr(z_theta_md_c), ptr(z_rho_md_c));
    } else {
      for (k = 1; k <= n_cca_lev; ++k) {
        for (i = 1; i <= n_mdcld; ++i) {
          if (k >= iccb_md_c(i) && k <= icct_md_c(i)) {
            cca_md_c(i, k) = cca_2d_md_c(i);
          }
        }
      }
    }
    { const int _e97 = n_cca_lev;
    for (k = 1; k <= _e97; ++k) {
      { const int _e98 = n_mdcld;
      for (i = 1; i <= _e98; ++i) {
        cca(mdcldi(i), k) = (cca(mdcldi(i), k) + cca_md_c(i, k));
      } }
    } }
  }
  if ((n_mdcld_mult > 0)) {
    mdcldi_mult = A1<int>(1, n_mdcld_mult);
    iccb_md_mult_c = A1<int>(1, n_mdcld_mult);
    icct_md_mult_c = A1<int>(1, n_mdcld_mult);
    freeze_lev_md_mult_c = A1<int>(1, n_mdcld_mult);
    cca_2d_md_mult_c = A1<double>(1, n_mdcld_mult);
    cca_md_mult_c = A2<double>(1, n_cca_lev, 1, n_mdcld_mult);
    ccw_md_mult_c = A2<double>(1, nlev, 1, n_mdcld_mult);
    z_theta_md_mult_c = A2<double>(1, nlev, 1, n_mdcld_mult);
    z_rho_md_mult_c = A2<double>(1, nlev, 1, n_mdcld_mult);
    p_lyr_bnds_md_mult_c = A2<double>(0, nlev, 1, n_mdcld_mult);
    for (i = 1; i <= n_mdcld_mult; ++i) {
      mdcldi_mult(i) = dum2(i);
      iccb_md_mult_c(i) = 0;
      icct_md_mult_c(i) = 0;
      freeze_lev_md_mult_c(i) = freeze_lev(mdcldi_mult(i));
      cca_2d_md_mult_c(i) = cca_2d(mdcldi_mult(i));
      for (k = 1; k <= nlev; ++k) {
        ccw_md_mult_c(k, i) = ccw(mdcldi_mult(i), k);
        z_theta_md_mult_c(k, i) = z_theta(mdcldi_mult(i), k);
        z_rho_md_mult_c(k, i) = z_rho(mdcldi_mult(i), k);
        p_lyr_bnds_md_mult_c(k, i) = p_layer_boundaries(mdcldi_mult(i), k);
      }
      p_lyr_bnds_md_mult_c(0, i) = p_layer_boundaries(mdcldi_mult(i), 0);
      for (k = 1; k <= n_cca_lev; ++k) {
        cca_md_mult_c(k, i) = 0.0;
      }
    }
    for (i = 1; i <= n_mdcld_mult; ++i) {
      for (k = 2; k <= nlev; ++k) {
        if (((ccw_md_mult_c(k, i) > 0.0) && (iccb_md_mult_c(i) == 0)) && (icct_md_mult_c(i) == 0)) {
          iccb_md_mult_c(i) = k;
        }
        if ((((ccw_md_mult_c(k, i) <= 0.0) && (ccw_md_mult_c((k - 1), i) > 0.0)) && (iccb_md_mult_c(i) != 0)) && (icct_md_mult_c(i) == 0)) {
          icct_md_mult_c(i) = (k - 1);
        }
        if ((iccb_md_mult_c(i) != 0) && (icct_md_mult_c(i) != 0)) {
          if (l_anvil) {
            calc_3d_cca(1, 1, nlev, n_cca_lev, nbl, &iccb_md_mult_c(i), &icct_md_mult_c(i), &p_lyr_bnds_md_mult_c(0, i), &freeze_lev_md_mult_c(i), &cca_2d_md_mult_c(i), &cca_md_mult_c(1, i), &z_theta_md_mult_c(1, i), &z_rho_md_mult_c(1, i));
          } else {
            for (j = iccb_md_mult_c(i); j <= icct_md_mult_c(i); ++j) {
              cca_md_mult_c(j, i) = cca_2d_md_mult_c(i);
            }
          }
          iccb_md_mult_c(i) = 0;
          icct_md_mult_c(i) = 0;
        }
      }
    }
    for (i = 1; i <= n_mdcld_mult; ++i) {
      for (k = 1; k <= n_cca_lev; ++k) {
        cca(mdcldi_mult(i), k) = (cca(mdcldi_mult(i), k) + cca_md_mult_c(k, i));
      }
    }
  }
  if (l_scm_convss_dg) {
    throw std::runtime_error("mid_conv_6a: lines 2986-2998 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics
