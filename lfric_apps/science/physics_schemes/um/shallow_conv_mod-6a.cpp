// shallow_conv_mod-6a (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/shallow_conv_mod-6a.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/fortran.hpp"
#include "support/farray.hpp"
#include "support/f2c_rt.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/wtrac_conv_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"
#include "science/physics_schemes/um/modules/cv_run_mod.hpp"
#include "science/physics_schemes/um/modules/cv_param_mod.hpp"
#include "science/physics_schemes/um/modules/cv_dependent_switch_mod.hpp"
#include "science/physics_schemes/um/modules/cv_stash_flg_mod.hpp"
#include "science/physics_schemes/um/modules/bl_option_mod.hpp"
#include "science/physics_schemes/um/modules/layer_cn_6a_mod.hpp"
#include "science/physics_schemes/um/flag_wet-flagw3c.hpp"
#include "science/physics_schemes/um/layer_cn_mod-6a.hpp"
#include "science/physics_schemes/um/lift_par_mod-6a.hpp"
#include "science/physics_schemes/um/water_loading_mod-6a.hpp"
#include "science/physics_schemes/um/lift_undil_par_mod-6a.hpp"
#include "science/physics_schemes/um/convec2_mod-6a.hpp"
#include "science/physics_schemes/um/mix_ipert_mod-6a.hpp"
#include "science/physics_schemes/um/evap_bcb_nodd_all-evpuda6a.hpp"
#include "science/physics_schemes/um/dd_all_call-ddacall6a.hpp"
#include "science/physics_schemes/um/shallow_grad_stress-sgrdstrs4a.hpp"
#include "science/physics_schemes/um/shallow_base_stress-shbsstrs4a.hpp"
#include "science/physics_schemes/um/shallow_cmt_incr-shcmtinc4a.hpp"
#include "science/physics_schemes/um/cmt_heating_mod-6a.hpp"
#include "science/physics_schemes/um/cor_engy_mod-6a.hpp"
#include "science/physics_schemes/um/correct_small_q_conv.hpp"

namespace lfric::physics {

// shallow_conv_6a (shallow_conv_mod-6a.f90 lines 47-2528)
void shallow_conv_6a(int nbl, int nlev, int ntra, int n_wtrac, int n_cca_lev, int n_sh, int trlev, lg* bland_p, double* delthvu_p, double* exner_rho_p, double* exner_layer_centres_p, double* exner_layer_boundaries_p, lg l_q_interact, lg l_tracer, int* ntml_p, int* ntpar_p, double* pstar_p, double* p_layer_centres_p, double* p_layer_boundaries_p, double* z_theta_p, double* z_rho_p, double* r_theta_p, double* r_rho_p, double* rho_theta_p, double* rho_dry_theta_p, double* rho_dry_p, double* r2rho_th_p, double* r2rho_p, double* dr_across_th_p, double* dr_across_rh_p, double* conv_prog_precip_p, double* q_p, double* th_p, double timestep, double* u_p, double* v_p, double* uw0_p, double* vw0_p, double* wstar_p, double* wthvs_p, double* entrain_coef_p, double* delta_smag_p, double* zlcl_uv_p, double* tnuc_nlcl_p, double* ztop_uv_p, int* freeze_lev_p, double* recip_pstar_p, double* qse_p, lg l_scm_convss_dg, double* ccp_strength_p, double* cf_frozen_p, double* cf_liquid_p, double* qcf_p, double* qcl_p, double* tracer_p, void* wtrac_e_p, double* w2p_p, double* conv_prog_flx_p, void* scm_convss_dg_p, double* cape_out_p, double* cclwp_p, double* ccw_p, double* cca_p, double* dbcfbydt_p, double* dcffbydt_p, double* dcflbydt_p, double* dqbydt_p, double* dqcfbydt_p, double* dqclbydt_p, double* dthbydt_p, double* dubydt_p, double* dvbydt_p, double* dtrabydt_p, double* detrain_up_p, double* detrain_dwn_p, double* entrain_up_p, double* entrain_dwn_p, int* iccb_p, int* icct_p, double* lcca_p, int* lcbase_p, int* lctop_p, double* rain_p, double* snow_p, double* rain_3d_p, double* snow_3d_p, double* up_flux_p, double* up_flux_half_p, double* dwn_flux_p, double* uw_shall_p, double* vw_shall_p, double* tcw_p, double* cca_2d_p, int* kterm_p, double* ind_shallow_p, double* dt_dd_p, double* dq_dd_p, double* area_ud_p) {
  using planet_constants_mod::cp;
  using planet_constants_mod::r;
  using planet_constants_mod::kappa;
  using planet_constants_mod::pref;
  using planet_constants_mod::repsilon;
  using planet_constants_mod::c_virtual;
  using planet_constants_mod::g;
  using water_constants_mod::lc;
  using water_constants_mod::lf;
  using water_constants_mod::tm;
  using cv_run_mod::l_mom;
  using cv_run_mod::sh_pert_opt;
  using cv_run_mod::cca2d_sh_opt;
  using cv_run_mod::c_mass_sh;
  using cv_run_mod::l_cv_conserve_check;
  using cv_run_mod::l_eman_dd;
  using cv_run_mod::l_snow_rain;
  using cv_run_mod::l_cmt_heating;
  using cv_run_mod::cldbase_opt_sh;
  using cv_run_mod::l_conv_prog_flx;
  using cv_param_mod::total_condensed_water;
  using cv_param_mod::grant_lock;
  using cv_param_mod::grant_lock_over;
  using cv_param_mod::thpixs_shallow;
  using cv_param_mod::qpixs_shallow;
  using cv_param_mod::c_mass;
  using cv_param_mod::max_sh_thpert;
  using cv_param_mod::min_sh_thpert;
  using cv_param_mod::max_sh_qpert_fac;
  using cv_param_mod::sh_wstar_closure;
  using cv_param_mod::sh_grey_closure;
  using cv_param_mod::term_undil;
  using cv_dependent_switch_mod::sh_on;
  using cv_dependent_switch_mod::sh_new_termc;
  using cv_stash_flg_mod::flg_up_flx;
  using cv_stash_flg_mod::flg_up_flx_half;
  using cv_stash_flg_mod::flg_dwn_flx;
  using cv_stash_flg_mod::flg_entr_up;
  using cv_stash_flg_mod::flg_detr_up;
  using cv_stash_flg_mod::flg_entr_dwn;
  using cv_stash_flg_mod::flg_detr_dwn;
  using cv_stash_flg_mod::flg_uw_shall;
  using cv_stash_flg_mod::flg_vw_shall;
  using cv_stash_flg_mod::flg_mf_shall;
  using cv_stash_flg_mod::flg_area_ud;
  using bl_option_mod::kprof_cu;
  using bl_option_mod::off;
  using layer_cn_6a_mod::shallow;
  using wtrac_conv_mod::l_wtrac_conv;
  V1<lg> bland{bland_p, 1};
  V1<double> delthvu{delthvu_p, 1};
  V2<double> exner_rho{exner_rho_p, 1, (n_sh), 1};
  V2<double> exner_layer_centres{exner_layer_centres_p, 1, (n_sh), 0};
  V2<double> exner_layer_boundaries{exner_layer_boundaries_p, 1, (n_sh), 0};
  V1<int> ntml{ntml_p, 1};
  V1<int> ntpar{ntpar_p, 1};
  V1<double> pstar{pstar_p, 1};
  V2<double> p_layer_centres{p_layer_centres_p, 1, (n_sh), 0};
  V2<double> p_layer_boundaries{p_layer_boundaries_p, 1, (n_sh), 0};
  V2<double> z_theta{z_theta_p, 1, (n_sh), 1};
  V2<double> z_rho{z_rho_p, 1, (n_sh), 1};
  V2<double> r_theta{r_theta_p, 1, (n_sh), 0};
  V2<double> r_rho{r_rho_p, 1, (n_sh), 1};
  V2<double> rho_theta{rho_theta_p, 1, (n_sh), 1};
  V2<double> rho_dry_theta{rho_dry_theta_p, 1, (n_sh), 1};
  V2<double> rho_dry{rho_dry_p, 1, (n_sh), 1};
  V2<double> r2rho_th{r2rho_th_p, 1, (n_sh), 1};
  V2<double> r2rho{r2rho_p, 1, (n_sh), 1};
  V2<double> dr_across_th{dr_across_th_p, 1, (n_sh), 1};
  V2<double> dr_across_rh{dr_across_rh_p, 1, (n_sh), 1};
  V2<double> conv_prog_precip{conv_prog_precip_p, 1, (n_sh), 1};
  V2<double> q{q_p, 1, (n_sh), 1};
  V2<double> th{th_p, 1, (n_sh), 1};
  V2<double> u{u_p, 1, (n_sh), 1};
  V2<double> v{v_p, 1, (n_sh), 1};
  V1<double> uw0{uw0_p, 1};
  V1<double> vw0{vw0_p, 1};
  V1<double> wstar{wstar_p, 1};
  V1<double> wthvs{wthvs_p, 1};
  V1<double> entrain_coef{entrain_coef_p, 1};
  V1<double> delta_smag{delta_smag_p, 1};
  V1<double> zlcl_uv{zlcl_uv_p, 1};
  V1<double> tnuc_nlcl{tnuc_nlcl_p, 1};
  V1<double> ztop_uv{ztop_uv_p, 1};
  V1<int> freeze_lev{freeze_lev_p, 1};
  V1<double> recip_pstar{recip_pstar_p, 1};
  V2<double> qse{qse_p, 1, (n_sh), 1};
  V1<double> ccp_strength{ccp_strength_p, 1};
  V2<double> cf_frozen{cf_frozen_p, 1, (n_sh), 1};
  V2<double> cf_liquid{cf_liquid_p, 1, (n_sh), 1};
  V2<double> qcf{qcf_p, 1, (n_sh), 1};
  V2<double> qcl{qcl_p, 1, (n_sh), 1};
  V3<double> tracer{tracer_p, 1, (n_sh), 1, (trlev), 1};
  V2<double> w2p{w2p_p, 1, (n_sh), 1};
  V2<double> conv_prog_flx{conv_prog_flx_p, 1, (n_sh), 1};
  V1<double> cape_out{cape_out_p, 1};
  V1<double> cclwp{cclwp_p, 1};
  V2<double> ccw{ccw_p, 1, (n_sh), 1};
  V2<double> cca{cca_p, 1, (n_sh), 1};
  V2<double> dbcfbydt{dbcfbydt_p, 1, (n_sh), 1};
  V2<double> dcffbydt{dcffbydt_p, 1, (n_sh), 1};
  V2<double> dcflbydt{dcflbydt_p, 1, (n_sh), 1};
  V2<double> dqbydt{dqbydt_p, 1, (n_sh), 1};
  V2<double> dqcfbydt{dqcfbydt_p, 1, (n_sh), 1};
  V2<double> dqclbydt{dqclbydt_p, 1, (n_sh), 1};
  V2<double> dthbydt{dthbydt_p, 1, (n_sh), 1};
  V2<double> dubydt{dubydt_p, 1, (n_sh), 1};
  V2<double> dvbydt{dvbydt_p, 1, (n_sh), 1};
  V3<double> dtrabydt{dtrabydt_p, 1, (n_sh), 1, (nlev), 1};
  V2<double> detrain_up{detrain_up_p, 1, (n_sh), 1};
  V2<double> detrain_dwn{detrain_dwn_p, 1, (n_sh), 1};
  V2<double> entrain_up{entrain_up_p, 1, (n_sh), 1};
  V2<double> entrain_dwn{entrain_dwn_p, 1, (n_sh), 1};
  V1<int> iccb{iccb_p, 1};
  V1<int> icct{icct_p, 1};
  V1<double> lcca{lcca_p, 1};
  V1<int> lcbase{lcbase_p, 1};
  V1<int> lctop{lctop_p, 1};
  V1<double> rain{rain_p, 1};
  V1<double> snow{snow_p, 1};
  V2<double> rain_3d{rain_3d_p, 1, (n_sh), 1};
  V2<double> snow_3d{snow_3d_p, 1, (n_sh), 1};
  V2<double> up_flux{up_flux_p, 1, (n_sh), 1};
  V2<double> up_flux_half{up_flux_half_p, 1, (n_sh), 1};
  V2<double> dwn_flux{dwn_flux_p, 1, (n_sh), 1};
  V2<double> uw_shall{uw_shall_p, 1, (n_sh), 1};
  V2<double> vw_shall{vw_shall_p, 1, (n_sh), 1};
  V1<double> tcw{tcw_p, 1};
  V1<double> cca_2d{cca_2d_p, 1};
  V1<int> kterm{kterm_p, 1};
  V1<double> ind_shallow{ind_shallow_p, 1};
  V2<double> dt_dd{dt_dd_p, 1, (n_sh), 1};
  V2<double> dq_dd{dq_dd_p, 1, (n_sh), 1};
  V2<double> area_ud{area_ud_p, 1, (n_sh), 1};
  const double cfl_limit = 1.0;
  const double minflx = std::numeric_limits<double>::min();
  const double qmin = 1.0e-8;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "SHALLOW_CONV_6A";
  [[maybe_unused]] A1<int> index1(1, n_sh);
  [[maybe_unused]] A1<int> index2(1, n_sh);
  [[maybe_unused]] int ncposs = uninit_value<int>();
  [[maybe_unused]] int nconv = uninit_value<int>();
  [[maybe_unused]] A1<double> amdetk(1, n_sh);
  [[maybe_unused]] double b_calc = uninit_value<double>();
  [[maybe_unused]] double c_calc = uninit_value<double>();
  [[maybe_unused]] A1<double> cape(1, n_sh);
  [[maybe_unused]] A1<double> fcape(1, n_sh);
  [[maybe_unused]] double dq_sat_env = uninit_value<double>();
  [[maybe_unused]] A1<double> dcpbydt(1, n_sh);
  [[maybe_unused]] A1<double> depth(1, n_sh);
  [[maybe_unused]] A1<double> ekp14(1, n_sh);
  [[maybe_unused]] A1<double> ekp34(1, n_sh);
  [[maybe_unused]] A1<double> exk(1, n_sh);
  [[maybe_unused]] A1<double> exkp1(1, n_sh);
  [[maybe_unused]] A1<double> flxmax(1, n_sh);
  [[maybe_unused]] A1<double> flx_init(1, n_sh);
  [[maybe_unused]] A1<double> flx_init_new(1, n_sh);
  [[maybe_unused]] A1<double> flxmax_init(1, n_sh);
  [[maybe_unused]] A1<double> max_cfl(1, n_sh);
  [[maybe_unused]] double decay_amount = uninit_value<double>();
  [[maybe_unused]] A1<double> p_lcl(1, n_sh);
  [[maybe_unused]] A2<double> precip(1, n_sh, 1, nlev);
  [[maybe_unused]] A1<double> pk(1, n_sh);
  [[maybe_unused]] A1<double> pkp1(1, n_sh);
  [[maybe_unused]] A1<double> delpk(1, n_sh);
  [[maybe_unused]] A1<double> delpkp1(1, n_sh);
  [[maybe_unused]] A1<double> delpkp12(1, n_sh);
  [[maybe_unused]] A1<double> delp_uv_k(1, n_sh);
  [[maybe_unused]] A1<double> delp_uv_kp1(1, n_sh);
  [[maybe_unused]] A1<double> q_lcl(1, n_sh);
  [[maybe_unused]] A1<double> qse_lcl(1, n_sh);
  [[maybe_unused]] A1<double> rhum(1, n_sh);
  [[maybe_unused]] A1<double> t_lcl(1, n_sh);
  [[maybe_unused]] A1<double> th_lcl(1, n_sh);
  [[maybe_unused]] double dthv_ma = uninit_value<double>();
  [[maybe_unused]] A1<double> thv_pert(1, n_sh);
  [[maybe_unused]] A1<double> thpert(1, n_sh);
  [[maybe_unused]] A1<double> qpert(1, n_sh);
  [[maybe_unused]] double rho_k = uninit_value<double>();
  [[maybe_unused]] A1<int> start_lev(1, n_sh);
  [[maybe_unused]] A1<double> wsc(1, n_sh);
  [[maybe_unused]] A1<double> wsc_o_mb(1, n_sh);
  [[maybe_unused]] A1<double> w_max(1, n_sh);
  [[maybe_unused]] A1<lg> bgmk(1, n_sh);
  [[maybe_unused]] A1<lg> blatent(1, n_sh);
  [[maybe_unused]] A2<lg> bwater(1, n_sh, 2, nlev);
  [[maybe_unused]] A1<lg> blowst(1, n_sh);
  [[maybe_unused]] A1<lg> bterm(1, n_sh);
  [[maybe_unused]] A1<lg> bconv(1, n_sh);
  [[maybe_unused]] A1<lg> bcposs(1, n_sh);
  [[maybe_unused]] double qpi = uninit_value<double>();
  [[maybe_unused]] A2<double> qp(1, n_sh, 1, nlev);
  [[maybe_unused]] double thpi = uninit_value<double>();
  [[maybe_unused]] A2<double> thp(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> up(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> vp(1, n_sh, 1, nlev);
  [[maybe_unused]] A3<double> trap(1, n_sh, 1, nlev, 1, ntra);
  [[maybe_unused]] A2<double> flx(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> xsbmin_v(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> thpixs_v(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> qpixs_v(1, n_sh, 1, nlev);
  [[maybe_unused]] A3<double> qpixs_v_wtrac;
  [[maybe_unused]] A3<double> ratio_wtrac;
  [[maybe_unused]] A2<double> qclp(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> qcfp(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> qu(1, n_sh, 1, nlev);
  [[maybe_unused]] A2<double> thu(1, n_sh, 1, nlev);
  [[maybe_unused]] A1<int> nlcl_uv(1, n_sh);
  [[maybe_unused]] A1<int> ntop_uv(1, n_sh);
  [[maybe_unused]] A1<int> n_0degc(1, n_sh);
  [[maybe_unused]] A1<int> cu_term(1, n_sh);
  [[maybe_unused]] A1<int> cu_tend(1, n_sh);
  [[maybe_unused]] double exk_temp = uninit_value<double>();
  [[maybe_unused]] A1<double> eflux_u_ud(1, n_sh);
  [[maybe_unused]] A1<double> eflux_v_ud(1, n_sh);
  [[maybe_unused]] A1<double> mb(1, n_sh);
  [[maybe_unused]] A2<double> p_uv(1, nlev, 1, n_sh);
  [[maybe_unused]] A2<double> phalf_uv(1, nlev, 1, n_sh);
  [[maybe_unused]] A1<double> plcl_uv(1, n_sh);
  [[maybe_unused]] A1<double> ptop_uv(1, n_sh);
  [[maybe_unused]] A2<double> rho_uv(1, nlev, 1, n_sh);
  [[maybe_unused]] A2<double> uw(1, nlev, 1, n_sh);
  [[maybe_unused]] A2<double> ue_p(1, nlev, 1, n_sh);
  [[maybe_unused]] A2<double> vw(1, nlev, 1, n_sh);
  [[maybe_unused]] A2<double> ve_p(1, nlev, 1, n_sh);
  [[maybe_unused]] A1<double> zcld(1, n_sh);
  [[maybe_unused]] lg l_mom_gk = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_mom_gk_stable = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] A1<int> det_lev(1, n_sh);
  [[maybe_unused]] int nterm = uninit_value<int>();
  [[maybe_unused]] A1<int> index_nterm(1, n_sh);
  [[maybe_unused]] double tempnum = uninit_value<double>();
  [[maybe_unused]] A1<double> scale_f(1, n_sh);
  [[maybe_unused]] A1<double> weight_param(1, n_sh);
  [[maybe_unused]] A1<double> deltaktot(1, n_sh);
  [[maybe_unused]] int nnodd = uninit_value<int>();
  [[maybe_unused]] A1<int> index_nodd(1, n_sh);
  [[maybe_unused]] int npossdd = uninit_value<int>();
  [[maybe_unused]] A1<int> index_possdd(1, n_sh);
  [[maybe_unused]] int kmax_term = uninit_value<int>();
  [[maybe_unused]] double deltap_cld = uninit_value<double>();
  [[maybe_unused]] int ntpar_max = uninit_value<int>();
  [[maybe_unused]] A1<lg> bgmkp1(1, n_sh);
  [[maybe_unused]] A1<double> qpkp1(1, n_sh);
  [[maybe_unused]] A1<double> qclpkp1(1, n_sh);
  [[maybe_unused]] A1<double> qcfpkp1(1, n_sh);
  [[maybe_unused]] A1<double> thpkp1(1, n_sh);
  [[maybe_unused]] A1<double> qlkp1(1, n_sh);
  [[maybe_unused]] A1<double> qfkp1(1, n_sh);
  [[maybe_unused]] A1<double> frezkp1(1, n_sh);
  [[maybe_unused]] A1<double> watldek(1, n_sh);
  [[maybe_unused]] A1<double> watldpk(1, n_sh);
  [[maybe_unused]] A1<double> watldekp1(1, n_sh);
  [[maybe_unused]] A1<double> watldpkp1(1, n_sh);
  [[maybe_unused]] A1<double> dummy1(1, n_sh);
  [[maybe_unused]] A1<double> dummy2(1, n_sh);
  [[maybe_unused]] A1<double> thrk(1, n_sh);
  [[maybe_unused]] A1<double> qrk(1, n_sh);
  [[maybe_unused]] A1<double> deltak(1, n_sh);
  [[maybe_unused]] A1<double> flxkp12_t(1, n_sh);
  [[maybe_unused]] A1<double> rbuoyk(1, n_sh);
  [[maybe_unused]] A1<double> rbuoykp1(1, n_sh);
  [[maybe_unused]] A1<double> rbuoyukp1(1, n_sh);
  [[maybe_unused]] A1<double> qsat_lcl(1, n_sh);
  [[maybe_unused]] double z_scale = uninit_value<double>();
  [[maybe_unused]] A1<lg> b_nodd(1, n_sh);
  [[maybe_unused]] A1<lg> b_dd(1, n_sh);
  [[maybe_unused]] A1<double> overlap_fac(1, n_sh);
  [[maybe_unused]] double zpr = uninit_value<double>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int i2 = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int ktra = uninit_value<int>();
  [[maybe_unused]] int kt = uninit_value<int>();
  [[maybe_unused]] int i_wt = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = n_sh;
  for (i = 1; i <= _e1; ++i) {
    blowst(i) = true;
    bconv(i) = false;
    bcposs(i) = false;
    b_nodd(i) = false;
    b_dd(i) = false;
    blatent(i) = false;
  } }
  { const int _e2 = n_sh;
  for (i = 1; i <= _e2; ++i) {
    kterm(i) = 0;
    ind_shallow(i) = 0.0;
    start_lev(i) = ntml(i);
  } }
  l_mom_gk = false;
  l_mom_gk_stable = false;
  { const int _e3 = nlev;
  for (k = 1; k <= _e3; ++k) {
    { const int _e4 = n_sh;
    for (i = 1; i <= _e4; ++i) {
      qp(i, k) = 0.0;
      thp(i, k) = 0.0;
      qclp(i, k) = 0.0;
      qcfp(i, k) = 0.0;
      flx(i, k) = 0.0;
      precip(i, k) = 0.0;
      ccw(i, k) = 0.0;
      area_ud(i, k) = 0.0;
    } }
  } }
  if ((sh_new_termc == term_undil)) {
    { const int _e5 = nlev;
    for (k = 1; k <= _e5; ++k) {
      { const int _e6 = n_sh;
      for (i = 1; i <= _e6; ++i) {
        qu(i, k) = 0.0;
        thu(i, k) = 0.0;
      } }
    } }
  }
  if (l_mom_gk) {
    { const int _e7 = nlev;
    for (k = 1; k <= _e7; ++k) {
      { const int _e8 = n_sh;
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
        { const int _e11 = n_sh;
        for (i = 1; i <= _e11; ++i) {
          trap(i, k, ktra) = 0.0;
        } }
      } }
    } }
  }
  if (wtrac_conv_mod::l_wtrac_conv) throw std::runtime_error("shallow_conv_6a: water tracers not ported");
  if (l_wtrac_conv) {
    throw std::runtime_error("shallow_conv_6a: lines 848-857 not ported (not run in the BOMEX reference)");
  }
  { const int _e9 = nlev;
  for (k = 1; k <= _e9; ++k) {
    { const int _e10 = n_sh;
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
    } }
  } }
  if (l_mom) {
    { const int _e11 = nlev;
    for (k = 1; k <= _e11; ++k) {
      { const int _e12 = n_sh;
      for (i = 1; i <= _e12; ++i) {
        dubydt(i, k) = 0.0;
        dvbydt(i, k) = 0.0;
      } }
    } }
  }
  if (l_tracer) {
    { const int _e16 = ntra;
    for (ktra = 1; ktra <= _e16; ++ktra) {
      { const int _e17 = nlev;
      for (k = 1; k <= _e17; ++k) {
        { const int _e18 = n_sh;
        for (i = 1; i <= _e18; ++i) {
          dtrabydt(i, k, ktra) = 0.0;
        } }
      } }
    } }
  }
  if (l_wtrac_conv) {
    throw std::runtime_error("shallow_conv_6a: lines 894-902 not ported (not run in the BOMEX reference)");
  }
  if ((flg_up_flx || flg_mf_shall)) {
    { const int _e13 = nlev;
    for (k = 1; k <= _e13; ++k) {
      { const int _e14 = n_sh;
      for (i = 1; i <= _e14; ++i) {
        up_flux(i, k) = 0.0;
      } }
    } }
  }
  if (flg_up_flx_half) {
    { const int _e15 = nlev;
    for (k = 1; k <= _e15; ++k) {
      { const int _e16 = n_sh;
      for (i = 1; i <= _e16; ++i) {
        up_flux_half(i, k) = 0.0;
      } }
    } }
  }
  if (flg_dwn_flx) {
    { const int _e17 = nlev;
    for (k = 1; k <= _e17; ++k) {
      { const int _e18 = n_sh;
      for (i = 1; i <= _e18; ++i) {
        dwn_flux(i, k) = 0.0;
      } }
    } }
  }
  if (flg_entr_up) {
    { const int _e19 = nlev;
    for (k = 1; k <= _e19; ++k) {
      { const int _e20 = n_sh;
      for (i = 1; i <= _e20; ++i) {
        entrain_up(i, k) = 0.0;
      } }
    } }
  }
  if (flg_detr_up) {
    { const int _e21 = nlev;
    for (k = 1; k <= _e21; ++k) {
      { const int _e22 = n_sh;
      for (i = 1; i <= _e22; ++i) {
        detrain_up(i, k) = 0.0;
      } }
    } }
  }
  if (flg_entr_dwn) {
    { const int _e23 = nlev;
    for (k = 1; k <= _e23; ++k) {
      { const int _e24 = n_sh;
      for (i = 1; i <= _e24; ++i) {
        entrain_dwn(i, k) = 0.0;
      } }
    } }
  }
  if (flg_detr_dwn) {
    { const int _e25 = nlev;
    for (k = 1; k <= _e25; ++k) {
      { const int _e26 = n_sh;
      for (i = 1; i <= _e26; ++i) {
        detrain_dwn(i, k) = 0.0;
      } }
    } }
  }
  if (l_mom) {
    if (flg_uw_shall) {
      { const int _e27 = nlev;
      for (k = 1; k <= _e27; ++k) {
        { const int _e28 = n_sh;
        for (i = 1; i <= _e28; ++i) {
          uw_shall(i, k) = 0.0;
        } }
      } }
    }
    if (flg_vw_shall) {
      { const int _e29 = nlev;
      for (k = 1; k <= _e29; ++k) {
        { const int _e30 = n_sh;
        for (i = 1; i <= _e30; ++i) {
          vw_shall(i, k) = 0.0;
        } }
      } }
    }
  }
  { const int _e31 = n_sh;
  for (i = 1; i <= _e31; ++i) {
    cca_2d(i) = 0.0;
    iccb(i) = 0;
    icct(i) = 0;
    tcw(i) = 0.0;
    cclwp(i) = 0.0;
    lcca(i) = 0.0;
    lctop(i) = 0;
    lcbase(i) = 0;
  } }
  { const int _e32 = n_cca_lev;
  for (k = 1; k <= _e32; ++k) {
    { const int _e33 = n_sh;
    for (i = 1; i <= _e33; ++i) {
      cca(i, k) = 0.0;
    } }
  } }
  { const int _e34 = n_sh;
  for (i = 1; i <= _e34; ++i) {
    flx_init(i) = 0.0;
    flx_init_new(i) = 0.0;
    cape(i) = 0.0;
    fcape(i) = 0.0;
    cape_out(i) = 0.0;
    dcpbydt(i) = 0.0;
    max_cfl(i) = 0.0;
    det_lev(i) = 0;
    deltaktot(i) = 0.0;
    eflux_u_ud(i) = 0.0;
    eflux_v_ud(i) = 0.0;
    rain(i) = 0.0;
    snow(i) = 0.0;
  } }
  if (l_wtrac_conv) {
    throw std::runtime_error("shallow_conv_6a: lines 1023-1028 not ported (not run in the BOMEX reference)");
  }
  if (l_mom) {
    k = 1;
    { const int _e35 = n_sh;
    for (i = 1; i <= _e35; ++i) {
      p_uv(k, i) = p_layer_boundaries(i, (k - 1));
      phalf_uv(k, i) = p_layer_centres(i, (k - 1));
      ue_p(k, i) = u(i, k);
      ve_p(k, i) = v(i, k);
    } }
    { const int _e36 = n_sh;
    for (i = 1; i <= _e36; ++i) {
      nlcl_uv(i) = (ntml(i) + 1);
      ntop_uv(i) = (ntpar(i) + 1);
      n_0degc(i) = freeze_lev(i);
    } }
    { const int _e37 = n_sh;
    for (i = 1; i <= _e37; ++i) {
      { const int _e38 = nlev;
      for (k = 2; k <= _e38; ++k) {
        p_uv(k, i) = p_layer_boundaries(i, (k - 1));
        phalf_uv(k, i) = p_layer_centres(i, (k - 1));
        ue_p(k, i) = u(i, k);
        ve_p(k, i) = v(i, k);
        exk_temp = frpow(((p_uv(k, i) / pref)), kappa);
        rho_uv(k, i) = ((2.0 * p_uv(k, i)) / (((r * exk_temp) * ((th(i, (k - 1)) + th(i, k))))));
      } }
      plcl_uv(i) = phalf_uv(nlcl_uv(i), i);
      ptop_uv(i) = phalf_uv(ntop_uv(i), i);
      rho_uv(1, i) = rho_uv(2, i);
    } }
  }
  { const int _e39 = (nlev - 1);
  for (k = 1; k <= _e39; ++k) {
    { const int _e40 = n_sh;
    for (i = 1; i <= _e40; ++i) {
      xsbmin_v(i, k) = (fmin2(((((p_layer_centres(i, k) - p_layer_centres(i, (k + 1)))) / 5000.0)), 1.0) * 0.2);
      thpixs_v(i, k) = (fmin2(((((p_layer_centres(i, k) - p_layer_centres(i, (k + 1)))) / 5000.0)), 1.0) * thpixs_shallow);
      qpixs_v(i, k) = qpixs_shallow;
    } }
  } }
  if (l_wtrac_conv) {
    throw std::runtime_error("shallow_conv_6a: lines 1095-1107 not ported (not run in the BOMEX reference)");
  }
  { const int _e41 = n_sh;
  for (i = 1; i <= _e41; ++i) {
    wsc(i) = frpow((((((delthvu(i) * c_mass) * wstar(i)) * g) / ((th(i, ntml(i)) * ((1.0 + (c_virtual * q(i, ntml(i))))))))), 0.3333);
    mb(i) = (c_mass_sh * wstar(i));
    zcld(i) = (ztop_uv(i) - zlcl_uv(i));
    wsc_o_mb(i) = (wsc(i) / mb(i));
    weight_param(i) = 1.0;
  } }
  if ((sh_pert_opt == 0)) {
    throw std::runtime_error("shallow_conv_6a: lines 1130-1136 not ported (not run in the BOMEX reference)");
  } else {
    { const int _e42 = n_sh;
    for (i = 1; i <= _e42; ++i) {
      k = ntml(i);
      p_lcl(i) = p_layer_boundaries(i, k);
      th_lcl(i) = th(i, k);
      t_lcl(i) = (th_lcl(i) * (frpow(((p_lcl(i) / pref)), kappa)));
      q_lcl(i) = q(i, k);
    } }
  }
  qsat(ptr(qse_lcl), ptr(t_lcl), ptr(p_lcl), n_sh);
  if ((sh_pert_opt == 0)) {
    throw std::runtime_error("shallow_conv_6a: lines 1161-1213 not ported (not run in the BOMEX reference)");
  } else {
    { const int _e43 = n_sh;
    for (i = 1; i <= _e43; ++i) {
      k = ntml(i);
      if ((t_lcl(i) > tm)) {
        dq_sat_env = (((repsilon * lc) * qse_lcl(i)) / (((r * t_lcl(i)) * t_lcl(i))));
        dthv_ma = (((((((lc / cp)) - (((1.0 + c_virtual)) * th(i, k)))) * dq_sat_env) * ((g / cp))) / ((1.0 + (((lc / cp)) * dq_sat_env))));
      } else {
        dq_sat_env = (((repsilon * ((lc + lf))) * qse_lcl(i)) / (((r * t_lcl(i)) * t_lcl(i))));
        dthv_ma = (((((((((lc + lf)) / cp)) - (((1.0 + c_virtual)) * th(i, k)))) * dq_sat_env) * ((g / cp))) / ((1.0 + (((((lc + lf)) / cp)) * dq_sat_env))));
      }
      b_calc = ((((t_lcl(i) * c_virtual) * dq_sat_env) + 1.0) + (c_virtual * qse_lcl(i)));
      rho_k = (p_layer_centres(i, k) / (((r * th(i, k)) * frpow(((p_layer_centres(i, k) / pref)), kappa))));
      dthv_ma = (-((dthv_ma * ((p_layer_centres(i, (k + 1)) - p_layer_centres(i, k)))) / ((rho_k * g))));
      if ((kprof_cu == off)) {
        thv_pert(i) = (((-((0.17 * wthvs(i)) / mb(i))) + (0.6 * dthv_ma)) - (((th(i, (k + 1)) * ((1.0 + (c_virtual * q(i, (k + 1)))))) - (th(i, k) * ((1.0 + (c_virtual * q(i, k))))))));
      } else {
        thv_pert(i) = ((0.6 * dthv_ma) - (((th(i, (k + 1)) * ((1.0 + (c_virtual * q(i, (k + 1)))))) - (th(i, k) * ((1.0 + (c_virtual * q(i, k))))))));
      }
      thv_pert(i) = fmax2(fmin2(thv_pert(i), max_sh_thpert), min_sh_thpert);
      c_calc = (((th_lcl(i) * c_virtual) * ((qse_lcl(i) - q_lcl(i)))) - thv_pert(i));
      thpert(i) = fmax2(fmin2((-(c_calc / b_calc)), max_sh_thpert), min_sh_thpert);
      thpixs_v(i, k) = thpert(i);
      qpert(i) = fmax2(fmin2(((qse_lcl(i) + (((frpow(((p_lcl(i) / pref)), kappa)) * thpert(i)) * dq_sat_env)) - q_lcl(i)), (max_sh_qpert_fac * qse_lcl(i))), 0.0);
      qpixs_v(i, ntml(i)) = qpert(i);
    } }
  }
  if (l_wtrac_conv) {
    throw std::runtime_error("shallow_conv_6a: lines 1294-1299 not ported (not run in the BOMEX reference)");
  }
  flag_wet(n_sh, n_sh, nlev, ptr(th), ptr(exner_layer_centres), ptr(bwater));
  if (((sh_on == 1) || (cldbase_opt_sh == sh_grey_closure))) {
    ntpar_max = (nlev - 3);
  } else {
    throw std::runtime_error("shallow_conv_6a: lines 1321-1328 not ported (not run in the BOMEX reference)");
  }
  { const int _e44 = ntpar_max;
  for (k = 2; k <= _e44; ++k) {
    { const int _e45 = n_sh;
    for (i = 1; i <= _e45; ++i) {
      bterm(i) = false;
    } }
    { const int _e46 = n_sh;
    for (i = 1; i <= _e46; ++i) {
      rhum(i) = (q(i, k) / qse(i, k));
    } }
    { const int _e47 = n_sh;
    for (i = 1; i <= _e47; ++i) {
      if (((!bconv(i)) && (det_lev(i) == 0))) {
        bgmk(i) = false;
        depth(i) = 0.0;
        thpi = (th(i, k) + thpixs_v(i, k));
        thp(i, k) = thpi;
        qpi = (q(i, k) + qpixs_v(i, k));
        qp(i, k) = qpi;
        if ((sh_new_termc == term_undil)) {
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
      { const int _e54 = ntra;
      for (ktra = 1; ktra <= _e54; ++ktra) {
        { const int _e55 = n_sh;
        for (i = 1; i <= _e55; ++i) {
          if ((!bconv(i))) {
            trap(i, k, ktra) = tracer(i, k, ktra);
          }
        } }
      } }
    }
    if (l_wtrac_conv) {
      throw std::runtime_error("shallow_conv_6a: lines 1388-1403 not ported (not run in the BOMEX reference)");
    }
    layer_cn_6a(k, n_sh, nlev, ptr(ntml), ptr(ntpar), ptr(start_lev), ptr(exner_layer_centres), ptr(p_layer_boundaries), ptr(p_layer_centres), ptr(z_rho), ptr(conv_prog_precip), ptr(recip_pstar), ptr(entrain_coef), ptr(rhum), ptr(ccp_strength), &z_theta(1, k), &z_rho(1, (k + 1)), &z_theta(1, (k + 1)), ptr(wsc_o_mb), ptr(qsat_lcl), ptr(w_max), shallow, ptr(bconv), ptr(pk), ptr(pkp1), ptr(exk), ptr(exkp1), ptr(delpk), ptr(delpkp12), ptr(delpkp1), ptr(delp_uv_k), ptr(delp_uv_kp1), ptr(ekp14), ptr(ekp34), ptr(amdetk));
    { const int _e48 = n_sh;
    for (i = 1; i <= _e48; ++i) {
      flxmax(i) = (delpk(i) / ((((1.0 + ekp14(i))) * timestep)));
    } }
    { const int _e49 = n_sh;
    for (i = 1; i <= _e49; ++i) {
      bcposs(i) = (bconv(i) || (k == ntml(i)));
    } }
    ncposs = 0;
    { const int _e50 = n_sh;
    for (i = 1; i <= _e50; ++i) {
      if (bcposs(i)) {
        ncposs = (ncposs + 1);
        index1(ncposs) = i;
      }
    } }
    if ((ncposs > 0)) {
      lift_par_6a(k, n_sh, n_wtrac, &th(1, k), &th(1, (k + 1)), &q(1, k), &q(1, (k + 1)), &qcl(1, k), &qcf(1, k), &qcl(1, (k + 1)), &qcf(1, (k + 1)), &pkp1(1), &exkp1(1), &thp(1, k), &qp(1, k), &qclp(1, k), &qcfp(1, k), &ekp14(1), &ekp34(1), l_q_interact, &bwater(1, (k + 1)), nullptr, nullptr, ptr(bgmkp1), ptr(thpkp1), ptr(qpkp1), ptr(qclpkp1), ptr(qcfpkp1), ptr(qlkp1), ptr(qfkp1), ptr(frezkp1), ptr(index1), ncposs);
      water_loading(n_sh, &qcl(1, k), &qcf(1, k), &qclp(1, k), &qcfp(1, k), ptr(watldek), ptr(watldpk), ptr(index1), ncposs);
      water_loading(n_sh, &qcl(1, (k + 1)), &qcf(1, k), ptr(qclpkp1), ptr(qcfpkp1), ptr(watldekp1), ptr(watldpkp1), ptr(index1), ncposs);
      if ((sh_new_termc == term_undil)) {
        lift_undil_par_6a(n_sh, &pkp1(1), &exkp1(1), &thu(1, k), &qu(1, k), &frezkp1(1), &bwater(1, (k + 1)), &thu(1, (k + 1)), &qu(1, (k + 1)), ptr(index1), ncposs);
      }
      { const int _e51 = ncposs;
      for (i = 1; i <= _e51; ++i) {
        rbuoyk(index1(i)) = ((thp(index1(i), k) * (((1.0 + (c_virtual * qp(index1(i), k))) - watldpk(index1(i))))) - (th(index1(i), k) * (((1.0 + (c_virtual * q(index1(i), k))) - watldek(index1(i))))));
        rbuoykp1(index1(i)) = ((thpkp1(index1(i)) * (((1.0 + (c_virtual * qpkp1(index1(i)))) - watldpkp1(index1(i))))) - (th(index1(i), (k + 1)) * (((1.0 + (c_virtual * q(index1(i), (k + 1)))) - watldekp1(index1(i))))));
        if ((sh_new_termc == term_undil)) {
          rbuoyukp1(index1(i)) = ((thu(index1(i), (k + 1)) * (((1.0 + (c_virtual * qu(index1(i), (k + 1)))) - watldpkp1(index1(i))))) - (th(index1(i), (k + 1)) * (((1.0 + (c_virtual * q(index1(i), (k + 1)))) - watldekp1(index1(i))))));
        }
        if ((k == ntml(index1(i)))) {
          bconv(index1(i)) = true;
          blowst(index1(i)) = true;
          flx(index1(i), k) = (((mb(index1(i)) * g) * p_layer_centres(index1(i), k)) / (((r * thp(index1(i), k)) * frpow(((p_layer_centres(index1(i), k) / pref)), kappa))));
          flx_init(index1(i)) = flx(index1(i), k);
          flxmax_init(index1(i)) = flxmax(index1(i));
        } else {
          blowst(index1(i)) = false;
        }
        xsbmin_v(index1(i), k) = thv_pert(index1(i));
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
      { const int _e53 = nconv;
      for (i = 1; i <= _e53; ++i) {
        dummy1(index2(i)) = 0.0;
        dummy2(index2(i)) = 0.0;
      } }
      if (((sh_on == 0) && (cldbase_opt_sh == sh_wstar_closure))) {
        throw std::runtime_error("shallow_conv_6a: lines 1585-1589 not ported (not run in the BOMEX reference)");
      }
      convec2_6a(k, n_sh, n_sh, nlev, ntra, n_wtrac, trlev, sh_on, sh_new_termc, ptr(start_lev), timestep, ptr(pk), ptr(pkp1), ptr(delpk), ptr(delpkp1), ptr(delp_uv_k), ptr(delp_uv_kp1), ptr(exk), ptr(exkp1), &th(1, k), &th(1, (k + 1)), &q(1, k), &q(1, (k + 1)), &qcl(1, k), &qcl(1, (k + 1)), &qcf(1, k), &qcf(1, (k + 1)), &qse(1, k), &qse(1, (k + 1)), &cf_liquid(1, k), &cf_liquid(1, (k + 1)), &cf_frozen(1, k), &cf_frozen(1, (k + 1)), &thp(1, k), &qp(1, k), &qclp(1, k), &qcfp(1, k), ptr(rbuoyk), ptr(rbuoykp1), ptr(rbuoyukp1), ptr(watldek), ptr(watldekp1), ptr(watldpk), ptr(watldpkp1), ptr(qlkp1), ptr(qfkp1), ptr(frezkp1), ptr(ekp14), ptr(ekp34), ptr(amdetk), &flx(1, k), ptr(flx_init), &u(1, k), &u(1, (k + 1)), &v(1, k), &v(1, (k + 1)), &up(1, k), &vp(1, k), ptr(tracer), &z_theta(1, k), &z_rho(1, (k + 1)), &z_theta(1, (k + 1)), l_q_interact, l_mom_gk, l_mom_gk_stable, l_tracer, ptr(bgmk), ptr(bgmkp1), &bwater(1, k), &bwater(1, (k + 1)), ptr(blowst), ptr(bland), ptr(lcbase), ptr(lctop), ptr(thpkp1), ptr(qpkp1), ptr(qclpkp1), ptr(qcfpkp1), &dthbydt(1, k), &dqbydt(1, k), &dqclbydt(1, k), &dqcfbydt(1, k), ptr(tcw), ptr(depth), ptr(cclwp), ptr(lcca), ptr(cape), ptr(fcape), ptr(dcpbydt), ptr(dummy1), ptr(dummy2), ptr(deltaktot), ptr(max_cfl), ptr(eflux_u_ud), ptr(eflux_v_ud), &dubydt(1, k), &dvbydt(1, k), ptr(dtrabydt), ptr(trap), nullptr, nullptr, &w2p(1, k), ptr(bterm), ptr(blatent), &xsbmin_v(1, k), ptr(iccb), ptr(icct), &dcflbydt(1, k), &dcffbydt(1, k), &dbcfbydt(1, k), &dthbydt(1, (k + 1)), &dqbydt(1, (k + 1)), &dqclbydt(1, (k + 1)), &dqcfbydt(1, (k + 1)), &dcflbydt(1, (k + 1)), &dcffbydt(1, (k + 1)), &dbcfbydt(1, (k + 1)), &precip(1, (k + 1)), ptr(thrk), ptr(qrk), ptr(deltak), ptr(flxkp12_t), &flx(1, (k + 1)), ptr(cca_2d), &ccw(1, (k + 1)), &up(1, (k + 1)), &vp(1, (k + 1)), &dubydt(1, (k + 1)), &dvbydt(1, (k + 1)), &w2p(1, (k + 1)), ptr(tnuc_nlcl), ptr(index2), nconv);
    }
    { const int _e54 = n_sh;
    for (i = 1; i <= _e54; ++i) {
      depth(i) = 0.0;
      bgmk(i) = false;
    } }
    if ((nconv > 0)) {
      { const int _e55 = nconv;
      for (i = 1; i <= _e55; ++i) {
        j = index2(i);
        bgmk(j) = bgmkp1(j);
      } }
      { const int _e56 = nconv;
      for (i = 1; i <= _e56; ++i) {
        j = index2(i);
        thp(j, (k + 1)) = thpkp1(j);
        qp(j, (k + 1)) = qpkp1(j);
        qclp(j, (k + 1)) = qclpkp1(j);
        qcfp(j, (k + 1)) = qcfpkp1(j);
      } }
    }
    if (l_scm_convss_dg) {
      throw std::runtime_error("shallow_conv_6a: lines 1690-1734 not ported (not run in the BOMEX reference)");
    }
    nterm = 0;
    { const int _e57 = n_sh;
    for (i = 1; i <= _e57; ++i) {
      if (bterm(i)) {
        nterm = (nterm + 1);
        index_nterm(nterm) = i;
      }
    } }
    if ((nterm > 0)) {
      { const int _e58 = nterm;
      for (j = 1; j <= _e58; ++j) {
        i = index_nterm(j);
        flx_init_new(i) = flx_init(i);
        if ((cldbase_opt_sh == sh_grey_closure)) {
          throw std::runtime_error("shallow_conv_6a: lines 1773-1800 not ported (not run in the BOMEX reference)");
        }
        max_cfl(i) = (max_cfl(i) * timestep);
        if ((max_cfl(i) > cfl_limit)) {
          flx_init_new(i) = ((flx_init_new(i) * cfl_limit) / max_cfl(i));
        }
        if ((flx_init_new(i) > flxmax_init(i))) {
          flx_init_new(i) = flxmax_init(i);
        }
        max_cfl(i) = 0.0;
      } }
      { const int _e59 = nterm;
      for (j = 1; j <= _e59; ++j) {
        i = index_nterm(j);
        if ((flx_init_new(i) > 0.0)) {
          scale_f(i) = (flx_init_new(i) / flx_init(i));
          cca_2d(i) = (cca_2d(i) + (0.06 * std::log(scale_f(i))));
          flx_init(i) = flx_init_new(i);
        }
        cca_2d(i) = fmax2(2.0e-5, cca_2d(i));
        cca_2d(i) = fmin2(1.0e+0, cca_2d(i));
      } }
      if (l_scm_convss_dg) {
        throw std::runtime_error("shallow_conv_6a: lines 1847-1864 not ported (not run in the BOMEX reference)");
      }
      { const int _e60 = nterm;
      for (j = 1; j <= _e60; ++j) {
        i = index_nterm(j);
        if (((((flx_init_new(i) <= minflx)) || ((((icct(i) - iccb(i))) <= 3))) || ((!blatent(i))))) {
          flx_init(i) = 0.0;
          flx_init_new(i) = 0.0;
          mb(i) = 0.0;
          scale_f(i) = 0.0;
          cca_2d(i) = 0.0;
          iccb(i) = 0;
          icct(i) = 0;
          tcw(i) = 0.0;
          cclwp(i) = 0.0;
          lcca(i) = 0.0;
          lctop(i) = 0;
          lcbase(i) = 0;
          kterm(i) = 0;
        } else {
          kterm(i) = k;
          ind_shallow(i) = 1.0;
        }
      } }
      { const int _e61 = (k + 1);
      for (kt = 2; kt <= _e61; ++kt) {
        { const int _e62 = nterm;
        for (j = 1; j <= _e62; ++j) {
          i = index_nterm(j);
          if ((kt >= ntml(i))) {
            dthbydt(i, kt) = (dthbydt(i, kt) * scale_f(i));
            dqbydt(i, kt) = (dqbydt(i, kt) * scale_f(i));
            dqclbydt(i, kt) = (dqclbydt(i, kt) * scale_f(i));
            dqcfbydt(i, kt) = (dqcfbydt(i, kt) * scale_f(i));
            dcflbydt(i, kt) = (dcflbydt(i, kt) * scale_f(i));
            dcffbydt(i, kt) = (dcffbydt(i, kt) * scale_f(i));
            dbcfbydt(i, kt) = (dbcfbydt(i, kt) * scale_f(i));
            if (l_mom) {
              dubydt(i, kt) = (dubydt(i, kt) * scale_f(i));
              dvbydt(i, kt) = (dvbydt(i, kt) * scale_f(i));
            }
            if (l_tracer) {
              for (ktra = 1; ktra <= ntra; ++ktra) {
                dtrabydt(i, kt, ktra) = (dtrabydt(i, kt, ktra) * scale_f(i));
              }
            }
            if (l_wtrac_conv) {
              throw std::runtime_error("shallow_conv_6a: lines 1922-1931 not ported (not run in the BOMEX reference)");
            }
            flx(i, kt) = (flx(i, kt) * scale_f(i));
            precip(i, kt) = (precip(i, kt) * scale_f(i));
          }
        } }
      } }
      { const int _e63 = nterm;
      for (j = 1; j <= _e63; ++j) {
        i = index_nterm(j);
      } }
      npossdd = 0;
      nnodd = 0;
      { const int _e64 = nterm;
      for (i = 1; i <= _e64; ++i) {
        i2 = index_nterm(i);
        tempnum = 0.0;
        if ((iccb(i2) > 0)) {
          deltap_cld = (p_layer_centres(i2, iccb(i2)) - p_layer_centres(i2, k));
          { const int _e65 = (k + 1);
          for (kt = iccb(i2); kt <= _e65; ++kt) {
            tempnum = (tempnum + precip(i2, kt));
          } }
        } else {
          deltap_cld = 0.0;
        }
        if ((((deltap_cld > 15000.0) && bgmk(i2)) && (tempnum > 1e-12))) {
          b_dd(i2) = true;
        } else {
          b_nodd(i2) = true;
        }
      } }
      { const int _e66 = nterm;
      for (j = 1; j <= _e66; ++j) {
        i = index_nterm(j);
        cape_out(i) = cape(i);
        dcpbydt(i) = 0.0;
        cape(i) = 0.0;
        bconv(i) = false;
        det_lev(i) = (k + 1);
      } }
    }
    if (flg_entr_up) {
      { const int _e67 = nconv;
      for (i = 1; i <= _e67; ++i) {
        j = index2(i);
        entrain_up(j, k) = ((((1.0 - deltak(j))) * ((1.0 - amdetk(j)))) * ((ekp14(j) + (ekp34(j) * ((1.0 + ekp14(j)))))));
      } }
    }
    if (flg_detr_up) {
      { const int _e68 = nconv;
      for (i = 1; i <= _e68; ++i) {
        j = index2(i);
        detrain_up(j, k) = (-((amdetk(j) + (deltak(j) * ((1.0 - amdetk(j)))))));
      } }
    }
    if (flg_up_flx_half) {
      { const int _e69 = nconv;
      for (i = 1; i <= _e69; ++i) {
        j = index2(i);
        up_flux_half(j, k) = ((((1.0 - deltak(j))) * ((1.0 - amdetk(j)))) * ((1.0 + ekp14(j))));
      } }
    }
  } }
  if (l_wtrac_conv) {
  }
  if (l_conv_prog_flx) {
    throw std::runtime_error("shallow_conv_6a: lines 2045-2051 not ported (not run in the BOMEX reference)");
  }
  if (l_scm_convss_dg) {
    throw std::runtime_error("shallow_conv_6a: lines 2059-2072 not ported (not run in the BOMEX reference)");
  }
  if ((flg_up_flx || flg_mf_shall)) {
    { const int _e70 = nlev;
    for (k = 1; k <= _e70; ++k) {
      { const int _e71 = n_sh;
      for (i = 1; i <= _e71; ++i) {
        up_flux(i, k) = flx(i, k);
      } }
    } }
  }
  if (flg_up_flx_half) {
    { const int _e72 = nlev;
    for (k = 1; k <= _e72; ++k) {
      { const int _e73 = n_sh;
      for (i = 1; i <= _e73; ++i) {
        up_flux_half(i, k) = (up_flux_half(i, k) * flx(i, k));
      } }
    } }
  }
  if (flg_entr_up) {
    { const int _e74 = nlev;
    for (k = 1; k <= _e74; ++k) {
      { const int _e75 = n_sh;
      for (i = 1; i <= _e75; ++i) {
        entrain_up(i, k) = (entrain_up(i, k) * flx(i, k));
      } }
    } }
  }
  if (flg_detr_up) {
    { const int _e76 = nlev;
    for (k = 1; k <= _e76; ++k) {
      { const int _e77 = n_sh;
      for (i = 1; i <= _e77; ++i) {
        detrain_up(i, k) = (detrain_up(i, k) * flx(i, k));
      } }
    } }
  }
  if (flg_area_ud) {
    { const int _e78 = nlev;
    for (k = 1; k <= _e78; ++k) {
      { const int _e79 = n_sh;
      for (i = 1; i <= _e79; ++i) {
        if ((flx(i, k) > 0.0)) {
          if ((w2p(i, k) > 0.0)) {
            area_ud(i, k) = (flx(i, k) / (((g * std::sqrt(w2p(i, k))) * rho_theta(i, k))));
            if ((area_ud(i, k) >= 1.0)) {
              area_ud(i, k) = (flx(i, k) / ((g * rho_theta(i, k))));
            }
          } else {
            throw std::runtime_error("shallow_conv_6a: lines 2135-2137 not ported (not run in the BOMEX reference)");
          }
        } else {
          area_ud(i, k) = 0.0;
        }
      } }
    } }
  }
  mix_ipert_6a(n_sh, nlev, nbl, n_wtrac, ptr(ntml), ptr(p_layer_boundaries), ptr(exner_layer_centres), ptr(dthbydt), ptr(dqbydt), nullptr, ptr(flx_init), ptr(thpert), ptr(qpert), nullptr);
  if ((l_eman_dd && l_snow_rain)) {
    throw std::runtime_error("shallow_conv_6a: lines 2171-2184 not ported (not run in the BOMEX reference)");
  } else {
    npossdd = 0;
    { const int _e80 = n_sh;
    for (i = 1; i <= _e80; ++i) {
      if (b_dd(i)) {
        npossdd = (npossdd + 1);
        index_possdd(npossdd) = i;
      }
    } }
    if ((npossdd > 0)) {
      kmax_term = 2;
      { const int _edd = npossdd;
      for (i = 1; i <= _edd; ++i) {
        if ((kterm(index_possdd(i)) > kmax_term)) {
          kmax_term = kterm(index_possdd(i));
        }
      } }
      dd_all_call_6a(n_sh, npossdd, kmax_term, nlev, trlev, ntra, n_wtrac, ptr(kterm), ptr(iccb), ptr(icct), ptr(index_possdd), l_tracer, &bwater(1, 2), ptr(exner_layer_centres), ptr(exner_layer_boundaries), ptr(p_layer_centres), ptr(p_layer_boundaries), ptr(pstar), ptr(recip_pstar), timestep, ptr(cca_2d), &thp(1, 1), &qp(1, 1), &th(1, 1), &q(1, 1), ptr(qse), ptr(trap), ptr(tracer), &flx(1, 1), &precip(1, 1), &dthbydt(1, 1), &dqbydt(1, 1), ptr(dtrabydt), ptr(rain), ptr(snow), ptr(rain_3d), ptr(snow_3d), nullptr, nullptr, ptr(dwn_flux), ptr(entrain_dwn), ptr(detrain_dwn), ptr(dt_dd), ptr(dq_dd));
    }
    nnodd = 0;
    { const int _e81 = n_sh;
    for (i = 1; i <= _e81; ++i) {
      if (b_nodd(i)) {
        nnodd = (nnodd + 1);
        index_nodd(nnodd) = i;
      }
    } }
    if ((nnodd > 0)) {
      kmax_term = 2;
      { const int _e82 = nnodd;
      for (i = 1; i <= _e82; ++i) {
        if ((kterm(index_nodd(i)) > kmax_term)) {
          kmax_term = kterm(index_nodd(i));
        }
      } }
      if ((kmax_term < nlev)) {
        kmax_term = (kmax_term + 1);
      }
      evap_bcb_nodd_all_6a(n_sh, nnodd, n_wtrac, kmax_term, ptr(kterm), ptr(iccb), ptr(index_nodd), &bwater(1, 2), ptr(exner_layer_centres), ptr(p_layer_centres), ptr(p_layer_boundaries), timestep, ptr(cca_2d), ptr(th), ptr(q), ptr(qse), ptr(precip), ptr(dthbydt), ptr(dqbydt), ptr(rain), ptr(snow), ptr(rain_3d), ptr(snow_3d), ptr(dt_dd), ptr(dq_dd), nullptr, nullptr);
    }
  }
  if (wtrac_conv_mod::l_wtrac_conv) throw std::runtime_error("shallow_conv_6a: water tracers not ported");
  if (l_mom) {
    if ((cldbase_opt_sh == sh_grey_closure)) {
      throw std::runtime_error("shallow_conv_6a: lines 2282-2292 not ported (not run in the BOMEX reference)");
    }
    nterm = 0;
    { const int _e83 = n_sh;
    for (i = 1; i <= _e83; ++i) {
      if (((mb(i) > 0.0) && (((ind_shallow(i) > 0.5) || (cldbase_opt_sh == sh_wstar_closure))))) {
        nterm = (nterm + 1);
        cu_term(nterm) = i;
        cu_tend(nterm) = i;
      }
    } }
    if ((nterm > 0)) {
      shallow_grad_stress(n_sh, n_sh, nterm, nlev, ptr(cu_term), ptr(nlcl_uv), ptr(ntop_uv), ptr(mb), ptr(wsc), ptr(wstar), ptr(zcld), ptr(plcl_uv), ptr(ptop_uv), ptr(p_uv), ptr(phalf_uv), ptr(rho_uv), ptr(ue_p), ptr(ve_p), timestep, ptr(weight_param), ptr(uw), ptr(vw));
      shallow_base_stress(n_sh, n_sh, n_sh, nlev, nterm, ptr(cu_term), ptr(cu_tend), ptr(nlcl_uv), ptr(ntop_uv), ptr(mb), ptr(wsc), ptr(zlcl_uv), ptr(uw0), ptr(vw0), ptr(plcl_uv), ptr(ptop_uv), ptr(ue_p), ptr(ve_p), ptr(phalf_uv), ptr(p_uv), ptr(rho_uv), timestep, ptr(weight_param), ptr(uw), ptr(vw), ptr(uw_shall), ptr(vw_shall));
      shallow_cmt_incr(n_sh, n_sh, n_sh, nlev, nterm, ptr(cu_term), ptr(cu_tend), ptr(nlcl_uv), ptr(ntop_uv), ptr(uw), ptr(vw), ptr(phalf_uv), ptr(rho_uv), ptr(zlcl_uv), ptr(dubydt), ptr(dvbydt));
    }
  }
  if ((l_mom && l_cmt_heating)) {
    cmt_heating(n_sh, nlev, ptr(z_theta), ptr(z_rho), ptr(exner_layer_centres), ptr(u), ptr(v), ptr(dubydt), ptr(dvbydt), ptr(dthbydt));
  }
  { const int _e84 = n_sh;
  for (i = 1; i <= _e84; ++i) {
    index1(i) = i;
  } }
  if (l_cv_conserve_check) {
    cor_engy_6a(n_sh, n_sh, nlev, n_wtrac, ptr(index1), timestep, ptr(p_layer_boundaries), ptr(exner_layer_centres), ptr(exner_rho), ptr(r_theta), ptr(r_rho), ptr(rho_dry), ptr(r2rho), ptr(rho_theta), ptr(rho_dry_theta), ptr(dr_across_rh), ptr(dubydt), ptr(dvbydt), ptr(dqclbydt), ptr(dqcfbydt), ptr(rain), ptr(snow), ptr(q), ptr(qcl), ptr(qcf), ptr(u), ptr(v), ptr(dthbydt), ptr(dqbydt), nullptr);
  }
  correct_small_q_conv(n_sh, n_sh, nlev, n_wtrac, ptr(index1), timestep, qmin, ptr(r2rho_th), ptr(dr_across_th), ptr(q), std::string("water"), std::string("Shallow"), ptr(dqbydt), nullptr);
  if (l_wtrac_conv) {
    throw std::runtime_error("shallow_conv_6a: lines 2381-2386 not ported (not run in the BOMEX reference)");
  }
  { const int _e85 = n_sh;
  for (i = 1; i <= _e85; ++i) {
    overlap_fac(i) = 0.0;
    if ((iccb(i) != 0)) {
      overlap_fac(i) = 1.0;
      if ((cca2d_sh_opt == grant_lock_over)) {
        overlap_fac(i) = ((2.0 * ((z_rho(i, (ntpar(i) + 1)) - z_rho(i, (ntml(i) + 1))))) / z_rho(i, (ntml(i) + 1)));
      }
    }
  } }
  { const auto _c86 = cca2d_sh_opt;
  if (_c86 == grant_lock || _c86 == grant_lock_over) {
    { const int _e87 = n_sh;
    for (i = 1; i <= _e87; ++i) {
      if ((iccb(i) != 0)) {
        tempnum = ((2.0 * mb(i)) / wsc(i));
        cca_2d(i) = fmax2(2.0e-5, tempnum);
        if ((cldbase_opt_sh == sh_grey_closure)) cca_2d(i) = (cca_2d(i) * weight_param(i));
        cca_2d(i) = fmin2(1.0, cca_2d(i));
        lcca(i) = cca_2d(i);
      }
    } }
  }
  else if (_c86 == total_condensed_water) {
  }
  }
  if ((cca2d_sh_opt == grant_lock_over)) {
    throw std::runtime_error("shallow_conv_6a: lines 2458-2466 not ported (not run in the BOMEX reference)");
  }
  { const int _e88 = nlev;
  for (k = 1; k <= _e88; ++k) {
    { const int _e89 = n_sh;
    for (i = 1; i <= _e89; ++i) {
      if ((iccb(i) != 0)) {
        if ((ccw(i, k) > 0.0)) {
          zpr = (((z_rho(i, k) - z_rho(i, (ntml(i) + 1)))) / ((z_rho(i, (ntpar(i) + 1)) - z_rho(i, (ntml(i) + 1)))));
          ccw(i, k) = (ccw(i, k) / overlap_fac(i));
          zpr = fmin2(1.0, zpr);
          cca(i, k) = (((overlap_fac(i) * cca_2d(i)) * 0.25) * ((1.0 + (3.0 * std::exp((-(5.0 * zpr)))))));
        }
      }
    } }
  } }
  if (l_scm_convss_dg) {
    throw std::runtime_error("shallow_conv_6a: lines 2505-2517 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics
