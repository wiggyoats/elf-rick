// bdy_expl2_1a (HoC boundary layer and Smith cloud), ported from the preprocessed Fortran by hoc/f2c/f2c.py
#include "science/physics_schemes/hoc/gen/bdy_expl2_1a.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/atm_fields_bounds_mod.hpp"
#include "science/physics_schemes/um/modules/bl_option_mod.hpp"
#include "science/physics_schemes/um/modules/cv_run_mod.hpp"
#include "jules/modules/jules_surface_mod.hpp"
#include "science/physics_schemes/hoc/modules/mym_option_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/turb_diff_mod.hpp"
#include "science/physics_schemes/um/modules/umprintmgr.hpp"
#include "science/physics_schemes/hoc/gen/fm_drag.hpp"
#include "science/physics_schemes/hoc/gen/mym_ctl.hpp"
#include "science/physics_schemes/hoc/gen/ex_coef.hpp"
#include "science/physics_schemes/hoc/gen/umprintmgr.hpp"
#include "science/physics_schemes/hoc/gen/mym_ex_flux_tq.hpp"

namespace lfric::physics::hoc {

// bdy_expl2_1a (bdy_expl2_1a.f90 lines 39-1302)
void bdy_expl2_1a(int bl_levels, double* p_theta_levels_p, int land_pts, int* land_index_p, double* u_p_p, double* v_p_p, double* u_0_px_p, double* v_0_px_p, double* pstar_p, double* p_rho_levs_p, double* rho_mix_p, double* rho_wet_tq_p, double* rdz_p, double* rdz_charney_grid_p, double* z_tq_p, double* z_uv_p, double* bt_p, double* bt_gb_p, double* bq_gb_p, double* flandg_p, double* rib_gb_p, double* sil_orog_land_p, double* z0m_eff_gb_p, double* q_p, double* qcf_p, double* qcl_p, double* t_p, double* qw_p, double* tl_p, double* fb_surf_p, double* u_s_p, double* zh_prev_p, double* ho2r2_orog_p, double* sd_orog_p, double* delta_smag_p, double* shear_p, strnewbldiag& bl_diag, double* zh_p, int* ntml_p, int* ntpar_p, lg* l_shallow_p, lg* cumulus_p, double* fqw_p, double* ftl_p, double* rhokh_p, double* rhokm_p, double* e_trb_p, double* tsq_trb_p, double* qsq_trb_p, double* cov_trb_p, double* zhpar_shcu_p, double* tau_fd_x_p, double* tau_fd_y_p, double* visc_m_p, double* visc_h_p, double* rhogamu_p, double* rhogamv_p, double* shallowc_p, double* cu_over_orog_p, double* bl_type_1_p, double* bl_type_2_p, double* bl_type_3_p, double* bl_type_4_p, double* bl_type_5_p, double* bl_type_6_p, double* bl_type_7_p, int* kent_p, double* we_lim_p, double* t_frac_p, double* zrzi_p, int* kent_dsc_p, double* we_lim_dsc_p, double* t_frac_dsc_p, double* zrzi_dsc_p, double* zhsc_p, int* ntdsc_p, int* nbdsc_p, double* wstar_p, double* wthvs_p, double* uw0_p, double* vw0_p, double* leonard_kl_tke_p) {
  using atm_fields_bounds_mod::pdims;
  using atm_fields_bounds_mod::tdims;
  using atm_fields_bounds_mod::tdims_l;
  using atm_fields_bounds_mod::pdims_s;
  using bl_option_mod::t_drain;
  using bl_option_mod::h_scale;
  using bl_option_mod::sg_orog_mixing;
  using bl_option_mod::one_third;
  using bl_option_mod::sg_shear;
  using bl_option_mod::sg_shear_enh_lambda;
  using cv_run_mod::l_param_conv;
  using jules_surface_mod::formdrag;
  using jules_surface_mod::explicit_stress;
  using mym_option_mod::bdy_tke;
  using mym_option_mod::deardorff;
  using mym_option_mod::mymodel25;
  using mym_option_mod::mymodel3;
  using mym_option_mod::tke_levels;
  using mym_option_mod::l_local_above_tkelvs;
  using mym_option_mod::l_3dtke;
  using planet_constants_mod::cp;
  using planet_constants_mod::g;
  using planet_constants_mod::vkman;
  using turb_diff_mod::l_subfilter_vert;
  using turb_diff_mod::l_subfilter_horiz;
  using turb_diff_mod::mix_factor;
  using umprintmgr::ummessage;
  V3<double> p_theta_levels{p_theta_levels_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 0, ((bl_levels + 1)) - (0) + 1};
  V1<int> land_index{land_index_p, 1};
  V3<double> u_p{u_p_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, (bl_levels)};
  V3<double> v_p{v_p_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, (bl_levels)};
  V2<double> u_0_px{u_0_px_p, pdims_s.i_start, (pdims_s.i_end) - (pdims_s.i_start) + 1, pdims_s.j_start, (pdims_s.j_end) - (pdims_s.j_start) + 1};
  V2<double> v_0_px{v_0_px_p, pdims_s.i_start, (pdims_s.i_end) - (pdims_s.i_start) + 1, pdims_s.j_start, (pdims_s.j_end) - (pdims_s.j_start) + 1};
  V2<double> pstar{pstar_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  V3<double> p_rho_levs{p_rho_levs_p, pdims_s.i_start, (pdims_s.i_end) - (pdims_s.i_start) + 1, pdims_s.j_start, (pdims_s.j_end) - (pdims_s.j_start) + 1, pdims_s.k_start, ((bl_levels + 1)) - (pdims_s.k_start) + 1};
  V3<double> rho_mix{rho_mix_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, ((bl_levels + 1))};
  V3<double> rho_wet_tq{rho_wet_tq_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> rdz{rdz_p, pdims_s.i_start, (pdims_s.i_end) - (pdims_s.i_start) + 1, pdims_s.j_start, (pdims_s.j_end) - (pdims_s.j_start) + 1, 1, (bl_levels)};
  V3<double> rdz_charney_grid{rdz_charney_grid_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> z_tq{z_tq_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> z_uv{z_uv_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, ((bl_levels + 1))};
  V3<double> bt{bt_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> bt_gb{bt_gb_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> bq_gb{bq_gb_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V2<double> flandg{flandg_p, pdims_s.i_start, (pdims_s.i_end) - (pdims_s.i_start) + 1, pdims_s.j_start, (pdims_s.j_end) - (pdims_s.j_start) + 1};
  V2<double> rib_gb{rib_gb_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1};
  V1<double> sil_orog_land{sil_orog_land_p, 1};
  V2<double> z0m_eff_gb{z0m_eff_gb_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  V3<double> q{q_p, tdims_l.i_start, (tdims_l.i_end) - (tdims_l.i_start) + 1, tdims_l.j_start, (tdims_l.j_end) - (tdims_l.j_start) + 1, tdims_l.k_start, (bl_levels) - (tdims_l.k_start) + 1};
  V3<double> qcf{qcf_p, tdims_l.i_start, (tdims_l.i_end) - (tdims_l.i_start) + 1, tdims_l.j_start, (tdims_l.j_end) - (tdims_l.j_start) + 1, tdims_l.k_start, (bl_levels) - (tdims_l.k_start) + 1};
  V3<double> qcl{qcl_p, tdims_l.i_start, (tdims_l.i_end) - (tdims_l.i_start) + 1, tdims_l.j_start, (tdims_l.j_end) - (tdims_l.j_start) + 1, tdims_l.k_start, (bl_levels) - (tdims_l.k_start) + 1};
  V3<double> t{t_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> qw{qw_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> tl{tl_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V2<double> fb_surf{fb_surf_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1};
  V2<double> u_s{u_s_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1};
  V2<double> zh_prev{zh_prev_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1};
  V1<double> ho2r2_orog{ho2r2_orog_p, 1};
  V1<double> sd_orog{sd_orog_p, 1};
  V2<double> delta_smag{delta_smag_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1};
  V3<double> shear{shear_p, tdims_l.i_start, (tdims_l.i_end) - (tdims_l.i_start) + 1, tdims_l.j_start, (tdims_l.j_end) - (tdims_l.j_start) + 1, 1, (bl_levels)};
  V2<double> zh{zh_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  V2<int> ntml{ntml_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  V2<int> ntpar{ntpar_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  V2<lg> l_shallow{l_shallow_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  V2<lg> cumulus{cumulus_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  V3<double> fqw{fqw_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> ftl{ftl_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> rhokh{rhokh_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> rhokm{rhokm_p, pdims_s.i_start, (pdims_s.i_end) - (pdims_s.i_start) + 1, pdims_s.j_start, (pdims_s.j_end) - (pdims_s.j_start) + 1, 1, (bl_levels)};
  V3<double> e_trb{e_trb_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> tsq_trb{tsq_trb_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> qsq_trb{qsq_trb_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> cov_trb{cov_trb_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V2<double> zhpar_shcu{zhpar_shcu_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  V3<double> tau_fd_x{tau_fd_x_p, pdims_s.i_start, (pdims_s.i_end) - (pdims_s.i_start) + 1, pdims_s.j_start, (pdims_s.j_end) - (pdims_s.j_start) + 1, 1, (bl_levels)};
  V3<double> tau_fd_y{tau_fd_y_p, pdims_s.i_start, (pdims_s.i_end) - (pdims_s.i_start) + 1, pdims_s.j_start, (pdims_s.j_end) - (pdims_s.j_start) + 1, 1, (bl_levels)};
  V3<double> visc_m{visc_m_p, tdims_l.i_start, (tdims_l.i_end) - (tdims_l.i_start) + 1, tdims_l.j_start, (tdims_l.j_end) - (tdims_l.j_start) + 1, 1, (bl_levels)};
  V3<double> visc_h{visc_h_p, tdims_l.i_start, (tdims_l.i_end) - (tdims_l.i_start) + 1, tdims_l.j_start, (tdims_l.j_end) - (tdims_l.j_start) + 1, 1, (bl_levels)};
  V3<double> rhogamu{rhogamu_p, pdims_s.i_start, (pdims_s.i_end) - (pdims_s.i_start) + 1, pdims_s.j_start, (pdims_s.j_end) - (pdims_s.j_start) + 1, 2, (bl_levels) - (2) + 1};
  V3<double> rhogamv{rhogamv_p, pdims_s.i_start, (pdims_s.i_end) - (pdims_s.i_start) + 1, pdims_s.j_start, (pdims_s.j_end) - (pdims_s.j_start) + 1, 2, (bl_levels) - (2) + 1};
  V2<double> shallowc{shallowc_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  V2<double> cu_over_orog{cu_over_orog_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  V2<double> bl_type_1{bl_type_1_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  V2<double> bl_type_2{bl_type_2_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  V2<double> bl_type_3{bl_type_3_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  V2<double> bl_type_4{bl_type_4_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  V2<double> bl_type_5{bl_type_5_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  V2<double> bl_type_6{bl_type_6_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  V2<double> bl_type_7{bl_type_7_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  V2<int> kent{kent_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  V3<double> we_lim{we_lim_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, (3)};
  V3<double> t_frac{t_frac_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, (3)};
  V3<double> zrzi{zrzi_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, (3)};
  V2<int> kent_dsc{kent_dsc_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  V3<double> we_lim_dsc{we_lim_dsc_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, (3)};
  V3<double> t_frac_dsc{t_frac_dsc_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, (3)};
  V3<double> zrzi_dsc{zrzi_dsc_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, (3)};
  V2<double> zhsc{zhsc_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  V2<int> ntdsc{ntdsc_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  V2<int> nbdsc{nbdsc_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  V2<double> wstar{wstar_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  V2<double> wthvs{wthvs_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  V2<double> uw0{uw0_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  V2<double> vw0{vw0_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  V4<double> leonard_kl_tke{leonard_kl_tke_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels) - (1) + 1, 1, (2)};
  const int k_log_layr = 2;
  const double max_ri = (0.01 * std::sqrt(std::numeric_limits<double>::max()));
  const std::string routinename = "BDY_EXPL2_1A";
  const int zhook_in = 0;
  const int zhook_out = 1;
  [[maybe_unused]] A3<double> dbdz(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 2, bl_levels);
  [[maybe_unused]] A3<double> dvdzm(pdims.i_start, pdims.i_end, pdims.j_start, pdims.j_end, 2, bl_levels);
  [[maybe_unused]] A2<double> rmlmax2(pdims.i_start, pdims.i_end, pdims.j_start, pdims.j_end);
  [[maybe_unused]] A3<double> ri(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 2, bl_levels);
  [[maybe_unused]] A3<double> rhokh_th_ri(pdims.i_start, pdims.i_end, pdims.j_start, pdims.j_end, 1, bl_levels);
  [[maybe_unused]] A3<double> rhokm_ri(pdims_s.i_start, pdims_s.i_end, pdims_s.j_start, pdims_s.j_end, 1, bl_levels);
  [[maybe_unused]] A3<double> weight_1dbl(pdims.i_start, pdims.i_end, pdims.j_start, pdims.j_end, 1, bl_levels);
  [[maybe_unused]] A3<double> weight_1dbl_rho(pdims.i_start, pdims.i_end, pdims.j_start, pdims.j_end, 1, bl_levels);
  [[maybe_unused]] A3<double> elm(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 2, bl_levels);
  [[maybe_unused]] A3<double> elh(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 2, bl_levels);
  [[maybe_unused]] A3<double> elh_rho(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 2, bl_levels);
  [[maybe_unused]] A2<double> cumulus_cth(pdims.i_start, pdims.i_end, pdims.j_start, pdims.j_end);
  [[maybe_unused]] A3<double> tke_loc(pdims.i_start, pdims.i_end, pdims.j_start, pdims.j_end, 2, bl_levels);
  [[maybe_unused]] A3<double> fm_3d(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, bl_levels);
  [[maybe_unused]] A3<double> fh_3d(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, bl_levels);
  [[maybe_unused]] A2<double> sigma_h(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end);
  [[maybe_unused]] A3<double> p_half(pdims.i_start, pdims.i_end, pdims.j_start, pdims.j_end, 1, bl_levels);
  [[maybe_unused]] A3<double> rneutml_sq(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, bl_levels);
  [[maybe_unused]] A3<double> visc_h_rho;
  [[maybe_unused]] A2<double> zh_local(pdims.i_start, pdims.i_end, pdims.j_start, pdims.j_end);
  [[maybe_unused]] A2<double> zhnl(pdims.i_start, pdims.i_end, pdims.j_start, pdims.j_end);
  [[maybe_unused]] A2<double> zdsc_base(pdims.i_start, pdims.i_end, pdims.j_start, pdims.j_end);
  [[maybe_unused]] A3<double> dtldz(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 2, bl_levels);
  [[maybe_unused]] A3<double> dqwdz(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 2, bl_levels);
  [[maybe_unused]] A3<double> dtldzm(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 2, bl_levels);
  [[maybe_unused]] A3<double> dqwdzm(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 2, bl_levels);
  [[maybe_unused]] A3<double> dudz(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 2, bl_levels);
  [[maybe_unused]] A3<double> dvdz(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 2, bl_levels);
  [[maybe_unused]] A2<int> ntml_local(pdims.i_start, pdims.i_end, pdims.j_start, pdims.j_end);
  [[maybe_unused]] A2<int> ntml_nl(pdims.i_start, pdims.i_end, pdims.j_start, pdims.j_end);
  [[maybe_unused]] A2<lg> unstable(pdims.i_start, pdims.i_end, pdims.j_start, pdims.j_end);
  [[maybe_unused]] A2<lg> dsc(pdims.i_start, pdims.i_end, pdims.j_start, pdims.j_end);
  [[maybe_unused]] A3<double> rhogamt(pdims.i_start, pdims.i_end, pdims.j_start, pdims.j_end, 2, bl_levels);
  [[maybe_unused]] A3<double> rhogamq(pdims.i_start, pdims.i_end, pdims.j_start, pdims.j_end, 2, bl_levels);
  [[maybe_unused]] double lambda_min = uninit_value<double>();
  [[maybe_unused]] double weight1 = uninit_value<double>();
  [[maybe_unused]] double weight2 = uninit_value<double>();
  [[maybe_unused]] double weight3 = uninit_value<double>();
  [[maybe_unused]] double r_weight1 = uninit_value<double>();
  [[maybe_unused]] double zpr = uninit_value<double>();
  [[maybe_unused]] double slope = uninit_value<double>();
  [[maybe_unused]] double grcp = uninit_value<double>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int ient = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = pdims.j_end;
  for (j = pdims.j_start; j <= _e1; ++j) {
    { const int _e2 = pdims.i_end;
    for (i = pdims.i_start; i <= _e2; ++i) {
      p_half(i, j, 1) = pstar(i, j);
    } }
  } }
  { const int _e3 = bl_levels;
  for (k = 2; k <= _e3; ++k) {
    { const int _e4 = pdims.j_end;
    for (j = pdims.j_start; j <= _e4; ++j) {
      { const int _e5 = pdims.i_end;
      for (i = pdims.i_start; i <= _e5; ++i) {
        p_half(i, j, k) = p_rho_levs(i, j, k);
      } }
    } }
  } }
  if ((formdrag == explicit_stress)) {
    fm_drag(land_pts, ptr(land_index), bl_levels, ptr(u_p), ptr(v_p), ptr(tl), ptr(qw), ptr(bt_gb), ptr(bq_gb), ptr(rho_wet_tq), ptr(z_uv), ptr(z_tq), ptr(z0m_eff_gb), ptr(zh_prev), ptr(rib_gb), ptr(sil_orog_land), &tau_fd_x(tdims.i_start, tdims.j_start, 1), &tau_fd_y(tdims.i_start, tdims.j_start, 1));
    if (bl_diag.l_ostressx) {
      throw std::runtime_error("bdy_expl2_1a: lines 602-608 not ported (not run in the BOMEX reference)");
    }
    if (bl_diag.l_ostressy) {
      throw std::runtime_error("bdy_expl2_1a: lines 611-617 not ported (not run in the BOMEX reference)");
    }
  }
  { const int _e6 = bl_levels;
  for (k = 1; k <= _e6; ++k) {
    { const int _e7 = pdims.j_end;
    for (j = pdims.j_start; j <= _e7; ++j) {
      { const int _e8 = pdims.i_end;
      for (i = pdims.i_start; i <= _e8; ++i) {
        weight_1dbl(i, j, k) = 1.0;
        weight_1dbl_rho(i, j, k) = 1.0;
      } }
    } }
  } }
  { const int _e9 = bl_levels;
  for (k = 2; k <= _e9; ++k) {
    { const int _e10 = pdims.j_end;
    for (j = pdims.j_start; j <= _e10; ++j) {
      { const int _e11 = pdims.i_end;
      for (i = pdims.i_start; i <= _e11; ++i) {
        ftl(i, j, k) = 0.0;
        fqw(i, j, k) = 0.0;
      } }
    } }
  } }
  { const int _e12 = pdims.j_end;
  for (j = pdims.j_start; j <= _e12; ++j) {
    { const int _e13 = pdims.i_end;
    for (i = pdims.i_start; i <= _e13; ++i) {
      ntml_nl(i, j) = ntml(i, j);
      dsc(i, j) = false;
      ntdsc(i, j) = 0;
      nbdsc(i, j) = 0;
      zhsc(i, j) = 0.0;
      zhnl(i, j) = 0.0;
      zdsc_base(i, j) = 0.0;
      kent(i, j) = 2;
      kent_dsc(i, j) = 2;
      { const int _e14 = 3;
      for (ient = 1; ient <= _e14; ++ient) {
        t_frac(i, j, ient) = 0.0;
        zrzi(i, j, ient) = 0.0;
        we_lim(i, j, ient) = 0.0;
        t_frac_dsc(i, j, ient) = 0.0;
        zrzi_dsc(i, j, ient) = 0.0;
        we_lim_dsc(i, j, ient) = 0.0;
      } }
      unstable(i, j) = ((fb_surf(i, j) > 0.0));
    } }
  } }
  if (l_subfilter_vert) {
    throw std::runtime_error("bdy_expl2_1a: lines 676-683 not ported (not run in the BOMEX reference)");
  }
  grcp = (g / cp);
  { const int _e15 = bl_levels;
  for (k = 2; k <= _e15; ++k) {
    { const int _e16 = pdims.j_end;
    for (j = pdims.j_start; j <= _e16; ++j) {
      { const int _e17 = pdims.i_end;
      for (i = pdims.i_start; i <= _e17; ++i) {
        dtldz(i, j, k) = ((((tl(i, j, k) - tl(i, j, (k - 1)))) * rdz_charney_grid(i, j, k)) + grcp);
        dqwdz(i, j, k) = (((qw(i, j, k) - qw(i, j, (k - 1)))) * rdz_charney_grid(i, j, k));
      } }
    } }
  } }
  { const int _e18 = bl_levels;
  for (k = 3; k <= _e18; ++k) {
    { const int _e19 = pdims.j_end;
    for (j = pdims.j_start; j <= _e19; ++j) {
      { const int _e20 = pdims.i_end;
      for (i = pdims.i_start; i <= _e20; ++i) {
        r_weight1 = (1.0 / ((z_uv(i, j, k) - z_uv(i, j, (k - 1)))));
        weight2 = (z_tq(i, j, (k - 1)) - z_uv(i, j, (k - 1)));
        weight3 = (z_uv(i, j, k) - z_tq(i, j, (k - 1)));
        dtldzm(i, j, k) = ((((weight2 * dtldz(i, j, k)) + (weight3 * dtldz(i, j, (k - 1))))) * r_weight1);
        dqwdzm(i, j, k) = ((((weight2 * dqwdz(i, j, k)) + (weight3 * dqwdz(i, j, (k - 1))))) * r_weight1);
        dbdz(i, j, k) = (g * (((bt_gb(i, j, (k - 1)) * dtldzm(i, j, k)) + (bq_gb(i, j, (k - 1)) * dqwdzm(i, j, k)))));
      } }
    } }
  } }
  k = 2;
  { const int _e21 = pdims.j_end;
  for (j = pdims.j_start; j <= _e21; ++j) {
    { const int _e22 = pdims.i_end;
    for (i = pdims.i_start; i <= _e22; ++i) {
      dtldzm(i, j, k) = dtldz(i, j, k);
      dqwdzm(i, j, k) = dqwdz(i, j, k);
      dbdz(i, j, k) = (g * (((bt_gb(i, j, (k - 1)) * dtldz(i, j, k)) + (bq_gb(i, j, (k - 1)) * dqwdz(i, j, k)))));
    } }
  } }
  { const int _e23 = bl_levels;
  for (k = 2; k <= _e23; ++k) {
    { const int _e24 = pdims.j_end;
    for (j = pdims.j_start; j <= _e24; ++j) {
      { const int _e25 = pdims.i_end;
      for (i = pdims.i_start; i <= _e25; ++i) {
        dudz(i, j, k) = (((u_p(i, j, k) - u_p(i, j, (k - 1)))) * rdz(i, j, k));
        dvdz(i, j, k) = (((v_p(i, j, k) - v_p(i, j, (k - 1)))) * rdz(i, j, k));
      } }
    } }
  } }
  if ((((!l_subfilter_vert)) && ((!l_3dtke)))) {
    throw std::runtime_error("bdy_expl2_1a: lines 746-753 not ported (not run in the BOMEX reference)");
  } else {
    { const int _e26 = bl_levels;
    for (k = 2; k <= _e26; ++k) {
      { const int _e27 = pdims.j_end;
      for (j = pdims.j_start; j <= _e27; ++j) {
        { const int _e28 = pdims.i_end;
        for (i = pdims.i_start; i <= _e28; ++i) {
          dvdzm(i, j, k) = fmax2(1.0e-12, shear(i, j, (k - 1)));
        } }
      } }
    } }
  }
  if (((l_subfilter_horiz || l_subfilter_vert) || l_3dtke)) {
    { const int _e29 = pdims.j_end;
    for (j = pdims.j_start; j <= _e29; ++j) {
      { const int _e30 = pdims.i_end;
      for (i = pdims.i_start; i <= _e30; ++i) {
        rmlmax2(i, j) = fipow(((mix_factor * delta_smag(i, j))), 2);
      } }
    } }
    { const int _e31 = bl_levels;
    for (k = 1; k <= _e31; ++k) {
      { const int _e32 = pdims.j_end;
      for (j = pdims.j_start; j <= _e32; ++j) {
        { const int _e33 = pdims.i_end;
        for (i = pdims.i_start; i <= _e33; ++i) {
          rneutml_sq(i, j, k) = (1.0 / (((1.0 / fipow(((vkman * ((z_tq(i, j, k) + z0m_eff_gb(i, j))))), 2)) + (1.0 / rmlmax2(i, j)))));
        } }
      } }
    } }
  }
  { const int _e34 = pdims.j_end;
  for (j = pdims.j_start; j <= _e34; ++j) {
    { const int _e35 = pdims.i_end;
    for (i = pdims.i_start; i <= _e35; ++i) {
      sigma_h(i, j) = 0.0;
    } }
  } }
  { const int _e36 = land_pts;
  for (l = 1; l <= _e36; ++l) {
    j = ((((land_index(l) - 1)) / pdims.i_end) + 1);
    i = (land_index(l) - (((j - 1)) * pdims.i_end));
    sigma_h(i, j) = fmin2(sd_orog(l), 300.0);
  } }
  if (((sg_orog_mixing == sg_shear) || (sg_orog_mixing == sg_shear_enh_lambda))) {
    { const int _e37 = bl_levels;
    for (k = 2; k <= _e37; ++k) {
      { const int _e38 = pdims.j_end;
      for (j = pdims.j_start; j <= _e38; ++j) {
        { const int _e39 = pdims.i_end;
        for (i = pdims.i_start; i <= _e39; ++i) {
          if ((sigma_h(i, j) > 1.0)) {
            zpr = (z_tq(i, j, (k - 1)) / sigma_h(i, j));
            weight1 = (0.5 * ((1.0 - std::tanh((4.0 * ((zpr - 1.0)))))));
            slope = (1.0 / std::sqrt((25.0 + fipow(((h_scale / sigma_h(i, j))), 2))));
            dvdzm(i, j, k) = fmax2(dvdzm(i, j, k), (((weight1 * slope) * t_drain) * dbdz(i, j, k)));
            if (((k == 2) && bl_diag.l_dvdzm)) bl_diag.dvdzm(i, 1) = (((weight1 * slope) * t_drain) * dbdz(i, j, k));
          }
        } }
      } }
    } }
  }
  if (((bdy_tke == mymodel25) || (bdy_tke == mymodel3))) {
    mym_ctl(bl_levels, bdy_tke, bl_diag, ptr(z_uv), ptr(z_tq), ptr(u_p), ptr(v_p), ptr(qw), ptr(tl), ptr(t), ptr(q), ptr(qcl), ptr(qcf), ptr(bq_gb), ptr(bt_gb), ptr(rho_mix), ptr(rho_wet_tq), ptr(fqw), ptr(ftl), ptr(dtldzm), ptr(dqwdzm), ptr(dudz), ptr(dvdz), ptr(dbdz), ptr(dvdzm), ptr(delta_smag), ptr(p_theta_levels), ptr(p_half), ptr(u_s), ptr(fb_surf), ptr(pstar), ptr(e_trb), ptr(tsq_trb), ptr(qsq_trb), ptr(cov_trb), ptr(rhokm), ptr(rhokh), ptr(zhpar_shcu), ptr(visc_m), ptr(visc_h), ptr(rhogamu), ptr(rhogamv), ptr(rhogamt), ptr(rhogamq), ptr(leonard_kl_tke));
  } else if ((bdy_tke == deardorff)) {
    throw std::runtime_error("bdy_expl2_1a: lines 852-871 not ported (not run in the BOMEX reference)");
  }
  if (bl_diag.l_rhokm) {
    throw std::runtime_error("bdy_expl2_1a: lines 880-886 not ported (not run in the BOMEX reference)");
  }
  if (bl_diag.l_rhokh) {
    throw std::runtime_error("bdy_expl2_1a: lines 890-896 not ported (not run in the BOMEX reference)");
  }
  if (((l_subfilter_horiz || l_subfilter_vert) || (((tke_levels < bl_levels) && l_local_above_tkelvs)))) {
    { const int _e40 = bl_levels;
    for (k = 2; k <= _e40; ++k) {
      { const int _e41 = pdims.j_end;
      for (j = pdims.j_start; j <= _e41; ++j) {
        { const int _e42 = pdims.i_end;
        for (i = pdims.i_start; i <= _e42; ++i) {
          ri(i, j, k) = (dbdz(i, j, k) / ((dvdzm(i, j, k) * dvdzm(i, j, k))));
          ri(i, j, k) = fmax2(fmin2(ri(i, j, k), max_ri), (-max_ri));
        } }
      } }
    } }
    if (bl_diag.l_gradrich) {
      { const int _e43 = bl_levels;
      for (k = 2; k <= _e43; ++k) {
        { const int _e44 = pdims.j_end;
        for (j = pdims.j_start; j <= _e44; ++j) {
          { const int _e45 = pdims.i_end;
          for (i = pdims.i_start; i <= _e45; ++i) {
            bl_diag.gradrich(i, k) = ri(i, j, k);
          } }
        } }
      } }
    }
    ex_coef(bl_levels, k_log_layr, bl_diag, ptr(sigma_h), ptr(flandg), ptr(dvdzm), ptr(ri), ptr(rho_wet_tq), ptr(z_uv), ptr(z_tq), ptr(z0m_eff_gb), ptr(zhnl), ptr(zhpar_shcu), ptr(zhsc), ptr(zdsc_base), ptr(ntpar), ptr(ntml_nl), ptr(ntdsc), ptr(nbdsc), ptr(cumulus_cth), ptr(rmlmax2), ptr(rneutml_sq), ptr(delta_smag), ptr(cumulus), ptr(weight_1dbl), lambda_min, ptr(zh_local), ptr(ntml_local), ptr(elm), ptr(elh), ptr(elh_rho), ptr(rhokm_ri), ptr(rhokh_th_ri), ptr(fm_3d), ptr(fh_3d), ptr(tke_loc));
    if (((tke_levels < bl_levels) && l_local_above_tkelvs)) {
      throw std::runtime_error("bdy_expl2_1a: lines 947-980 not ported (not run in the BOMEX reference)");
    }
    if ((l_subfilter_horiz || l_subfilter_vert)) {
      if ((l_3dtke && (((tke_levels < bl_levels) && l_local_above_tkelvs)))) {
        throw std::runtime_error("bdy_expl2_1a: lines 990-1007 not ported (not run in the BOMEX reference)");
      } else if ((!l_3dtke)) {
        throw std::runtime_error("bdy_expl2_1a: lines 1012-1029 not ported (not run in the BOMEX reference)");
      }
      if (l_subfilter_vert) {
        throw std::runtime_error("bdy_expl2_1a: lines 1037-1080 not ported (not run in the BOMEX reference)");
      }
    }
  }
  if (bl_diag.l_zht) {
    throw std::runtime_error("bdy_expl2_1a: lines 1103-1107 not ported (not run in the BOMEX reference)");
  }
  { const int _e46 = pdims.j_end;
  for (j = pdims.j_start; j <= _e46; ++j) {
    { const int _e47 = pdims.i_end;
    for (i = pdims.i_start; i <= _e47; ++i) {
      bl_type_1(i, j) = 0.0;
      bl_type_2(i, j) = 0.0;
      bl_type_3(i, j) = 0.0;
      bl_type_4(i, j) = 0.0;
      bl_type_5(i, j) = 0.0;
      bl_type_6(i, j) = 0.0;
      bl_type_7(i, j) = 0.0;
    } }
  } }
  { const int _e48 = pdims.j_end;
  for (j = pdims.j_start; j <= _e48; ++j) {
    { const int _e49 = pdims.i_end;
    for (i = pdims.i_start; i <= _e49; ++i) {
      if ((((!unstable(i, j)) && (!dsc(i, j))) && (!cumulus(i, j)))) {
        bl_type_1(i, j) = 1.0;
      } else if ((((!unstable(i, j)) && dsc(i, j)) && (!cumulus(i, j)))) {
        bl_type_2(i, j) = 1.0;
      } else if (((unstable(i, j) && (!cumulus(i, j))) && (!dsc(i, j)))) {
        throw std::runtime_error("bdy_expl2_1a: lines 1133-1140 not ported (not run in the BOMEX reference)");
      } else if (((unstable(i, j) && dsc(i, j)) && (!cumulus(i, j)))) {
        bl_type_4(i, j) = 1.0;
      } else if ((dsc(i, j) && cumulus(i, j))) {
        bl_type_5(i, j) = 1.0;
      } else if (((!dsc(i, j)) && cumulus(i, j))) {
        bl_type_6(i, j) = 1.0;
      }
    } }
  } }
  umprint(std::string(ummessage), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr);
  mym_ex_flux_tq(bl_levels, ptr(tl), ptr(qw), ptr(rhokh), ptr(rhogamt), ptr(rhogamq), ptr(rdz_charney_grid), ptr(ftl), ptr(fqw));
  if (bl_diag.l_rhogamu) {
    throw std::runtime_error("bdy_expl2_1a: lines 1167-1173 not ported (not run in the BOMEX reference)");
  }
  if (bl_diag.l_rhogamv) {
    throw std::runtime_error("bdy_expl2_1a: lines 1177-1183 not ported (not run in the BOMEX reference)");
  }
  if (bl_diag.l_rhogamt) {
    throw std::runtime_error("bdy_expl2_1a: lines 1187-1193 not ported (not run in the BOMEX reference)");
  }
  if (bl_diag.l_rhogamq) {
    throw std::runtime_error("bdy_expl2_1a: lines 1197-1203 not ported (not run in the BOMEX reference)");
  }
  { const int _e50 = pdims.j_end;
  for (j = pdims.j_start; j <= _e50; ++j) {
    { const int _e51 = pdims.i_end;
    for (i = pdims.i_start; i <= _e51; ++i) {
      uw0(i, j) = (-(rhokm(i, j, 1) * ((u_p(i, j, 1) - u_0_px(i, j)))));
      vw0(i, j) = (-(rhokm(i, j, 1) * ((v_p(i, j, 1) - v_0_px(i, j)))));
    } }
  } }
  { const int _e52 = pdims.j_end;
  for (j = pdims.j_start; j <= _e52; ++j) {
    { const int _e53 = pdims.i_end;
    for (i = pdims.i_start; i <= _e53; ++i) {
      wstar(i, j) = 0.0;
      wthvs(i, j) = 0.0;
      cu_over_orog(i, j) = 0.0;
      if (cumulus(i, j)) {
        throw std::runtime_error("bdy_expl2_1a: lines 1228-1235 not ported (not run in the BOMEX reference)");
      } else {
        ntml(i, j) = std::max<int>(ntml_nl(i, j), ntdsc(i, j));
      }
      if ((uw0(i, j) >= 5.0)) {
        uw0(i, j) = 5.0;
      } else if ((uw0(i, j) <= (-5.0))) {
        uw0(i, j) = (-5.0);
      }
      if ((vw0(i, j) >= 5.0)) {
        vw0(i, j) = 5.0;
      } else if ((vw0(i, j) <= (-5.0))) {
        vw0(i, j) = (-5.0);
      }
      if ((bl_diag.l_wstar && ((fb_surf(i, j) > 0.0)))) {
        bl_diag.wstar(i) = frpow(((zh(i, j) * fb_surf(i, j))), one_third);
      }
    } }
  } }
  if (l_param_conv) {
    throw std::runtime_error("bdy_expl2_1a: lines 1264-1283 not ported (not run in the BOMEX reference)");
  }
  { const int _e54 = pdims.j_end;
  for (j = pdims.j_start; j <= _e54; ++j) {
    { const int _e55 = pdims.i_end;
    for (i = pdims.i_start; i <= _e55; ++i) {
      if ((cumulus(i, j) && l_shallow(i, j))) {
        shallowc(i, j) = 1.0;
      } else {
        shallowc(i, j) = 0.0;
      }
    } }
  } }
  return;
}

}  // namespace lfric::physics::hoc
