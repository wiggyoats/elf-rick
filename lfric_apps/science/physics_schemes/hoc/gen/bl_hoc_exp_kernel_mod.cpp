// bl_hoc_exp_kernel_mod (HoC boundary layer and Smith cloud), ported from the preprocessed Fortran by hoc/f2c/f2c.py
#include "science/physics_schemes/hoc/gen/bl_hoc_exp_kernel_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/bl_option_mod.hpp"
#include "science/physics_schemes/um/modules/cv_run_mod.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/hoc/hand/bl_diag.hpp"
#include "science/physics_schemes/um/buoy_tq.hpp"
#include "science/physics_schemes/um/modules/mixing_config_mod.hpp"
#include "science/physics_schemes/hoc/modules/blayer_config_mod.hpp"
#include "science/physics_schemes/um/modules/microphysics_config_mod.hpp"
#include "science/physics_schemes/hoc/modules/jules_surface_config_mod.hpp"
#include "science/physics_schemes/hoc/gen/bl_diags_mod.hpp"
#include "science/physics_schemes/hoc/gen/atmos_physics2_save_restore.hpp"
#include "science/physics_schemes/hoc/gen/conv_diag-6a.hpp"
#include "science/physics_schemes/hoc/gen/bdy_expl2_1a.hpp"
#include "science/physics_schemes/hoc/gen/tr_mix.hpp"

namespace lfric::physics::hoc {

// bl_hoc_exp_code (bl_hoc_exp_kernel_mod.f90 lines 252-1269)
void bl_hoc_exp_code(int nlayers, int seg_len, double* theta_in_wth_p, double* rho_in_w3_p, double* rho_in_wth_p, double* wetrho_in_wth_p, double* exner_in_w3_p, double* exner_in_wth_p, double* u_in_w3_p, double* v_in_w3_p, double* w_in_wth_p, double* m_v_n_p, double* m_cl_n_p, double* m_ci_n_p, double* height_w3_p, double* height_wth_p, double* dz_wth_p, double* rdz_w3_p, double* dtrdz_wth_p, double* shear_p, double* delta_p, double* zh_2d_p, int* ntml_2d_p, int* cumulus_2d_p, double* tile_fraction_p, double* sd_orog_2d_p, double* peak_to_trough_orog_p, double* silhouette_area_orog_p, double* tile_temperature_p, double* cf_bulk_p, double* cf_liquid_p, double* tnuc_p, double* tnuc_nlcl_p, double* visc_m_blend_p, double* visc_h_blend_p, double* dw_bl_p, double* rhokm_bl_p, double* surf_interp_p, double* rhokh_bl_p, double* tke_bl_p, double* tsq_bl_p, double* qsq_bl_p, double* cov_bl_p, double* zhpar_shcu_2d_p, double* rhogamu_w3_p, double* rhogamv_w3_p, double* leonard_klm_tke_p, double* leonard_klh_tke_p, double* bq_bl_p, double* bt_bl_p, double* moist_flux_bl_p, double* heat_flux_bl_p, double* dtrdz_tq_bl_p, double* fd_taux_p, double* fd_tauy_p, double* sea_u_current_p, double* sea_v_current_p, V1<double>& master_length, double* gradrinr_p, V1<double>& rhogamu_bl, V1<double>& rhogamv_bl, V1<double>& rhogamt_bl, V1<double>& rhogamq_bl, V1<double>& tke_shr_prod, V1<double>& tke_boy_prod, V1<double>& tke_dissp, V1<double>& sm25, V1<double>& sh25, V1<double>& dbdz, V1<double>& dvdzm, double* z0m_eff_p, double* ustar_p, double* z_lcl_p, double* inv_depth_p, double* qcl_at_inv_top_p, int* shallow_flag_p, double* uw0_flux_p, double* vw0_flux_p, double* lcl_height_p, double* parcel_top_p, int* level_parcel_top_p, double* wstar_2d_p, double* thv_flux_p, double* parcel_buoyancy_p, double* qsat_at_lcl_p, int* bl_type_ind_p, int ndf_wth, int undf_wth, int* map_wth_p, int ndf_w3, int undf_w3, int* map_w3_p, int ndf_2d, int undf_2d, int* map_2d_p, int ndf_tile, int undf_tile, int* map_tile_p, int ndf_surf, int undf_surf, int* map_surf_p, int ndf_bl, int undf_bl, int* map_bl_p) {
  using bl_option_mod::l_noice_in_turb;
  using bl_option_mod::l_use_surf_in_ri;
  using cv_run_mod::i_convection_vn;
  using cv_run_mod::i_convection_vn_6a;
  using cv_run_mod::cldbase_opt_dp;
  using cv_run_mod::cldbase_opt_md;
  using nlsizes_namelist_mod::bl_levels;
  using planet_constants_mod::p_zero;
  using planet_constants_mod::kappa;
  using planet_constants_mod::planet_radius;
  const auto& lcrcp = planet_constants_mod::lcrcp_bl;
  const auto& lsrcp = planet_constants_mod::lsrcp_bl;
  strnewbldiag& bl_diag = hoc_bl_diag;  // hand
  using mixing_config_mod::smagorinsky;
  using mixing_config_mod::fullstress;
  using mixing_config_mod::leonard_tke;
  using blayer_config_mod::shcu_buoy;
  using blayer_config_mod::bdy_tke;
  using blayer_config_mod::bdy_tke_deardorff;
  using microphysics_config_mod::prog_tnuc;
  using jules_surface_config_mod::formdrag;
  using jules_surface_config_mod::formdrag_dist_drag;
  V1<double> theta_in_wth{theta_in_wth_p, 1};
  V1<double> rho_in_w3{rho_in_w3_p, 1};
  V1<double> rho_in_wth{rho_in_wth_p, 1};
  V1<double> wetrho_in_wth{wetrho_in_wth_p, 1};
  V1<double> exner_in_w3{exner_in_w3_p, 1};
  V1<double> exner_in_wth{exner_in_wth_p, 1};
  V1<double> u_in_w3{u_in_w3_p, 1};
  V1<double> v_in_w3{v_in_w3_p, 1};
  V1<double> w_in_wth{w_in_wth_p, 1};
  V1<double> m_v_n{m_v_n_p, 1};
  V1<double> m_cl_n{m_cl_n_p, 1};
  V1<double> m_ci_n{m_ci_n_p, 1};
  V1<double> height_w3{height_w3_p, 1};
  V1<double> height_wth{height_wth_p, 1};
  V1<double> dz_wth{dz_wth_p, 1};
  V1<double> rdz_w3{rdz_w3_p, 1};
  V1<double> dtrdz_wth{dtrdz_wth_p, 1};
  V1<double> shear{shear_p, 1};
  V1<double> delta{delta_p, 1};
  V1<double> zh_2d{zh_2d_p, 1};
  V1<int> ntml_2d{ntml_2d_p, 1};
  V1<int> cumulus_2d{cumulus_2d_p, 1};
  V1<double> tile_fraction{tile_fraction_p, 1};
  V1<double> sd_orog_2d{sd_orog_2d_p, 1};
  V1<double> peak_to_trough_orog{peak_to_trough_orog_p, 1};
  V1<double> silhouette_area_orog{silhouette_area_orog_p, 1};
  V1<double> tile_temperature{tile_temperature_p, 1};
  V1<double> cf_bulk{cf_bulk_p, 1};
  V1<double> cf_liquid{cf_liquid_p, 1};
  V1<double> tnuc{tnuc_p, 1};
  V1<double> tnuc_nlcl{tnuc_nlcl_p, 1};
  V1<double> visc_m_blend{visc_m_blend_p, 1};
  V1<double> visc_h_blend{visc_h_blend_p, 1};
  V1<double> dw_bl{dw_bl_p, 1};
  V1<double> rhokm_bl{rhokm_bl_p, 1};
  V1<double> surf_interp{surf_interp_p, 1};
  V1<double> rhokh_bl{rhokh_bl_p, 1};
  V1<double> tke_bl{tke_bl_p, 1};
  V1<double> tsq_bl{tsq_bl_p, 1};
  V1<double> qsq_bl{qsq_bl_p, 1};
  V1<double> cov_bl{cov_bl_p, 1};
  V1<double> zhpar_shcu_2d{zhpar_shcu_2d_p, 1};
  V1<double> rhogamu_w3{rhogamu_w3_p, 1};
  V1<double> rhogamv_w3{rhogamv_w3_p, 1};
  V1<double> leonard_klm_tke{leonard_klm_tke_p, 1};
  V1<double> leonard_klh_tke{leonard_klh_tke_p, 1};
  V1<double> bq_bl{bq_bl_p, 1};
  V1<double> bt_bl{bt_bl_p, 1};
  V1<double> moist_flux_bl{moist_flux_bl_p, 1};
  V1<double> heat_flux_bl{heat_flux_bl_p, 1};
  V1<double> dtrdz_tq_bl{dtrdz_tq_bl_p, 1};
  V1<double> fd_taux{fd_taux_p, 1};
  V1<double> fd_tauy{fd_tauy_p, 1};
  V1<double> sea_u_current{sea_u_current_p, 1};
  V1<double> sea_v_current{sea_v_current_p, 1};
  V1<double> gradrinr{gradrinr_p, 1};
  V1<double> z0m_eff{z0m_eff_p, 1};
  V1<double> ustar{ustar_p, 1};
  V1<double> z_lcl{z_lcl_p, 1};
  V1<double> inv_depth{inv_depth_p, 1};
  V1<double> qcl_at_inv_top{qcl_at_inv_top_p, 1};
  V1<int> shallow_flag{shallow_flag_p, 1};
  V1<double> uw0_flux{uw0_flux_p, 1};
  V1<double> vw0_flux{vw0_flux_p, 1};
  V1<double> lcl_height{lcl_height_p, 1};
  V1<double> parcel_top{parcel_top_p, 1};
  V1<int> level_parcel_top{level_parcel_top_p, 1};
  V1<double> wstar_2d{wstar_2d_p, 1};
  V1<double> thv_flux{thv_flux_p, 1};
  V1<double> parcel_buoyancy{parcel_buoyancy_p, 1};
  V1<double> qsat_at_lcl{qsat_at_lcl_p, 1};
  V1<int> bl_type_ind{bl_type_ind_p, 1};
  V2<int> map_wth{map_wth_p, 1, (ndf_wth), 1, (seg_len)};
  V2<int> map_w3{map_w3_p, 1, (ndf_w3), 1, (seg_len)};
  V2<int> map_2d{map_2d_p, 1, (ndf_2d), 1, (seg_len)};
  V2<int> map_tile{map_tile_p, 1, (ndf_tile), 1, (seg_len)};
  V2<int> map_surf{map_surf_p, 1, (ndf_surf), 1, (seg_len)};
  V2<int> map_bl{map_bl_p, 1, (ndf_bl), 1, (seg_len)};
  const int nscmdpkgs = 15;
  A1<lg> l_scmdiags(1, nscmdpkgs);  // hand: parameter array, all .false.
  for (int _i = 1; _i <= nscmdpkgs; ++_i) l_scmdiags(_i) = false;
  const lg l_extra_call = false;
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int n = uninit_value<int>();
  [[maybe_unused]] int land_field = uninit_value<int>();
  [[maybe_unused]] int error_code = uninit_value<int>();
  [[maybe_unused]] double weight1 = uninit_value<double>();
  [[maybe_unused]] double weight2 = uninit_value<double>();
  [[maybe_unused]] double weight3 = uninit_value<double>();
  [[maybe_unused]] lg l_spec_z0 = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_cape_opt = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] A2<double> z_rho(1, seg_len, 1, nlayers);
  [[maybe_unused]] A2<double> z_theta(1, seg_len, 1, nlayers);
  [[maybe_unused]] A2<double> bulk_cloud_fraction(1, seg_len, 1, nlayers);
  [[maybe_unused]] A2<double> rho_wet_tq(1, seg_len, 1, nlayers);
  [[maybe_unused]] A2<double> u_p(1, seg_len, 1, nlayers);
  [[maybe_unused]] A2<double> v_p(1, seg_len, 1, nlayers);
  [[maybe_unused]] A2<double> theta(1, seg_len, 1, nlayers);
  [[maybe_unused]] A2<double> p_rho_levels(1, seg_len, 1, nlayers);
  [[maybe_unused]] A2<double> exner_rho_levels(1, seg_len, 1, nlayers);
  [[maybe_unused]] A2<double> exner_theta_levels(1, seg_len, 1, nlayers);
  [[maybe_unused]] A2<double> bulk_cf_conv(1, seg_len, 1, nlayers);
  [[maybe_unused]] A2<double> qcf_conv(1, seg_len, 1, nlayers);
  [[maybe_unused]] A2<double> tnuc_new(1, seg_len, 1, nlayers);
  [[maybe_unused]] A2<double> r_rho_levels(1, seg_len, 1, nlayers);
  [[maybe_unused]] A2<double> fqw(1, seg_len, 1, bl_levels);
  [[maybe_unused]] A2<double> ftl(1, seg_len, 1, bl_levels);
  [[maybe_unused]] A2<double> rhokh(1, seg_len, 1, bl_levels);
  [[maybe_unused]] A2<double> bq_gb(1, seg_len, 1, bl_levels);
  [[maybe_unused]] A2<double> bt_gb(1, seg_len, 1, bl_levels);
  [[maybe_unused]] A2<double> rdz_charney_grid(1, seg_len, 1, bl_levels);
  [[maybe_unused]] A2<double> temperature(1, seg_len, 1, bl_levels);
  [[maybe_unused]] A2<double> qw(1, seg_len, 1, bl_levels);
  [[maybe_unused]] A2<double> tl(1, seg_len, 1, bl_levels);
  [[maybe_unused]] A2<double> bt(1, seg_len, 1, bl_levels);
  [[maybe_unused]] A2<double> bq(1, seg_len, 1, bl_levels);
  [[maybe_unused]] A2<double> bt_cld(1, seg_len, 1, bl_levels);
  [[maybe_unused]] A2<double> bq_cld(1, seg_len, 1, bl_levels);
  [[maybe_unused]] A2<double> a_qs(1, seg_len, 1, bl_levels);
  [[maybe_unused]] A2<double> a_dqsdt(1, seg_len, 1, bl_levels);
  [[maybe_unused]] A2<double> dqsdt(1, seg_len, 1, bl_levels);
  [[maybe_unused]] A2<double> rhokm(1, seg_len, 1, bl_levels);
  [[maybe_unused]] A2<double> tau_fd_x(1, seg_len, 1, bl_levels);
  [[maybe_unused]] A2<double> tau_fd_y(1, seg_len, 1, bl_levels);
  [[maybe_unused]] A2<double> rdz(1, seg_len, 1, bl_levels);
  [[maybe_unused]] A2<double> shear_3d(1, seg_len, 1, bl_levels);
  [[maybe_unused]] A2<double> visc_m(1, seg_len, 1, bl_levels);
  [[maybe_unused]] A2<double> visc_h(1, seg_len, 1, bl_levels);
  [[maybe_unused]] A2<double> tke_trb(1, seg_len, 1, bl_levels);
  [[maybe_unused]] A2<double> tsq_trb(1, seg_len, 1, bl_levels);
  [[maybe_unused]] A2<double> qsq_trb(1, seg_len, 1, bl_levels);
  [[maybe_unused]] A2<double> cov_trb(1, seg_len, 1, bl_levels);
  [[maybe_unused]] A2<double> rho_mix(1, seg_len, 1, (bl_levels + 1));
  [[maybe_unused]] A2<double> w_mixed(1, seg_len, 1, bl_levels);
  [[maybe_unused]] A2<double> w_flux(1, seg_len, 1, bl_levels);
  [[maybe_unused]] A2<double> rhokm_mix(1, seg_len, 1, bl_levels);
  [[maybe_unused]] A2<double> dtrdz_charney_grid(1, seg_len, 1, bl_levels);
  [[maybe_unused]] A2<double> rhogamu(1, seg_len, 2, bl_levels);
  [[maybe_unused]] A2<double> rhogamv(1, seg_len, 2, bl_levels);
  [[maybe_unused]] A3<double> leonard_kl_tke(1, seg_len, 1, bl_levels, 1, 2);
  [[maybe_unused]] A2<double> p_theta_levels(1, seg_len, 0, nlayers);
  [[maybe_unused]] A2<double> w(1, seg_len, 0, nlayers);
  [[maybe_unused]] A2<double> q(1, seg_len, 0, nlayers);
  [[maybe_unused]] A2<double> qcl(1, seg_len, 0, nlayers);
  [[maybe_unused]] A2<double> qcf(1, seg_len, 0, nlayers);
  [[maybe_unused]] A2<double> r_theta_levels(1, seg_len, 0, nlayers);
  [[maybe_unused]] A1<double> p_star(1, seg_len);
  [[maybe_unused]] A1<double> tstar(1, seg_len);
  [[maybe_unused]] A1<double> zh_prev(1, seg_len);
  [[maybe_unused]] A1<double> zlcl(1, seg_len);
  [[maybe_unused]] A1<double> zhpar(1, seg_len);
  [[maybe_unused]] A1<double> zh(1, seg_len);
  [[maybe_unused]] A1<double> dzh(1, seg_len);
  [[maybe_unused]] A1<double> wstar(1, seg_len);
  [[maybe_unused]] A1<double> wthvs(1, seg_len);
  [[maybe_unused]] A1<double> u_0_p(1, seg_len);
  [[maybe_unused]] A1<double> v_0_p(1, seg_len);
  [[maybe_unused]] A1<double> zlcl_uv(1, seg_len);
  [[maybe_unused]] A1<double> qsat_lcl(1, seg_len);
  [[maybe_unused]] A1<double> delthvu(1, seg_len);
  [[maybe_unused]] A1<double> bl_type_1(1, seg_len);
  [[maybe_unused]] A1<double> bl_type_2(1, seg_len);
  [[maybe_unused]] A1<double> bl_type_3(1, seg_len);
  [[maybe_unused]] A1<double> bl_type_4(1, seg_len);
  [[maybe_unused]] A1<double> bl_type_5(1, seg_len);
  [[maybe_unused]] A1<double> bl_type_6(1, seg_len);
  [[maybe_unused]] A1<double> bl_type_7(1, seg_len);
  [[maybe_unused]] A1<double> uw0(1, seg_len);
  [[maybe_unused]] A1<double> vw0(1, seg_len);
  [[maybe_unused]] A1<double> h_blend_orog(1, seg_len);
  [[maybe_unused]] A1<double> flandg(1, seg_len);
  [[maybe_unused]] A1<double> qcl_inv_top(1, seg_len);
  [[maybe_unused]] A1<double> fb_surf(1, seg_len);
  [[maybe_unused]] A1<double> rib_gb(1, seg_len);
  [[maybe_unused]] A1<double> z0m_eff_gb(1, seg_len);
  [[maybe_unused]] A1<double> zhsc(1, seg_len);
  [[maybe_unused]] A1<double> ustargbm(1, seg_len);
  [[maybe_unused]] A1<double> delta_smag(1, seg_len);
  [[maybe_unused]] A1<double> tnuc_nlcl_um(1, seg_len);
  [[maybe_unused]] A1<double> surf_dep_flux(1, seg_len);
  [[maybe_unused]] A2<double> t_frac(1, seg_len, 1, 3);
  [[maybe_unused]] A2<double> t_frac_dsc(1, seg_len, 1, 3);
  [[maybe_unused]] A2<double> we_lim(1, seg_len, 1, 3);
  [[maybe_unused]] A2<double> we_lim_dsc(1, seg_len, 1, 3);
  [[maybe_unused]] A2<double> zrzi(1, seg_len, 1, 3);
  [[maybe_unused]] A2<double> zrzi_dsc(1, seg_len, 1, 3);
  [[maybe_unused]] A1<int> ntml(1, seg_len);
  [[maybe_unused]] A1<int> ntpar(1, seg_len);
  [[maybe_unused]] A1<int> kent(1, seg_len);
  [[maybe_unused]] A1<int> kent_dsc(1, seg_len);
  [[maybe_unused]] A1<lg> land_sea_mask(1, seg_len);
  [[maybe_unused]] A1<lg> cumulus(1, seg_len);
  [[maybe_unused]] A1<lg> l_shallow(1, seg_len);
  [[maybe_unused]] A1<double> sil_orog_land_gb;
  [[maybe_unused]] A1<double> ho2r2_orog_gb;
  [[maybe_unused]] A1<double> sd_orog;
  [[maybe_unused]] A1<int> land_index;
  [[maybe_unused]] A2<double> rho_wet(1, seg_len, 1, nlayers);
  [[maybe_unused]] A2<double> conv_prog_precip(1, seg_len, 0, nlayers);
  [[maybe_unused]] A1<double> z0h_scm(1, seg_len);
  [[maybe_unused]] A1<double> z0m_scm(1, seg_len);
  [[maybe_unused]] A1<double> w_max(1, seg_len);
  [[maybe_unused]] A1<double> ql_ad(1, seg_len);
  [[maybe_unused]] A1<double> cin_undilute(1, seg_len);
  [[maybe_unused]] A1<double> cape_undilute(1, seg_len);
  [[maybe_unused]] A1<double> entrain_coef(1, seg_len);
  [[maybe_unused]] A1<double> ustar_in(1, seg_len);
  [[maybe_unused]] A1<double> g_ccp(1, seg_len);
  [[maybe_unused]] A1<double> h_ccp(1, seg_len);
  [[maybe_unused]] A1<double> ccp_strength(1, seg_len);
  [[maybe_unused]] A1<double> cu_over_orog(1, seg_len);
  [[maybe_unused]] A1<double> shallowc(1, seg_len);
  [[maybe_unused]] A1<double> flux_e(1, seg_len);
  [[maybe_unused]] A1<double> flux_h(1, seg_len);
  [[maybe_unused]] A1<double> z0msea(1, seg_len);
  [[maybe_unused]] A1<double> tstar_sea(1, seg_len);
  [[maybe_unused]] A1<double> tstar_land(1, seg_len);
  [[maybe_unused]] A1<double> ice_fract(1, seg_len);
  [[maybe_unused]] A1<double> tstar_sice(1, seg_len);
  [[maybe_unused]] A1<double> zhpar_shcu(1, seg_len);
  [[maybe_unused]] A1<int> nlcl(1, seg_len);
  [[maybe_unused]] A1<int> conv_type(1, seg_len);
  [[maybe_unused]] A1<int> nbdsc(1, seg_len);
  [[maybe_unused]] A1<int> ntdsc(1, seg_len);
  [[maybe_unused]] A1<lg> no_cumulus(1, seg_len);
  [[maybe_unused]] A1<lg> l_congestus(1, seg_len);
  [[maybe_unused]] A1<lg> l_congestus2(1, seg_len);
  [[maybe_unused]] A1<lg> l_mid(1, seg_len);
  [[maybe_unused]] A1<int> kent_dummy(1, seg_len);
  [[maybe_unused]] A1<double> zeroes_2d(1, seg_len);
  [[maybe_unused]] A2<double> zeroes_ent(1, seg_len, 1, 3);
  land_field = 0;
  { const int _e1 = seg_len;
  for (i = 1; i <= _e1; ++i) {
    flandg(i) = surf_interp((map_surf(1, i) + 0));
    if ((flandg(i) > 0.0)) {
      land_field = (land_field + 1);
    }
    fb_surf(i) = surf_interp((map_surf(1, i) + 6));
  } }
  land_index = A1<int>(1, land_field);
  l = 0;
  { const int _e2 = seg_len;
  for (i = 1; i <= _e2; ++i) {
    if ((flandg(i) > 0.0)) {
      l = (l + 1);
      land_index(l) = i;
    }
  } }
  if (l_use_surf_in_ri) {
    throw std::runtime_error("bl_hoc_exp_code: lines 589-597 not ported (not run in the BOMEX reference)");
  }
  sd_orog = A1<double>(1, land_field);
  ho2r2_orog_gb = A1<double>(1, land_field);
  sil_orog_land_gb = A1<double>(1, land_field);
  { const int _e3 = land_field;
  for (l = 1; l <= _e3; ++l) {
    sd_orog(l) = static_cast<double>(sd_orog_2d(map_2d(1, land_index(l))));
    ho2r2_orog_gb(l) = static_cast<double>(peak_to_trough_orog(map_2d(1, land_index(l))));
    sil_orog_land_gb(l) = static_cast<double>(silhouette_area_orog(map_2d(1, land_index(l))));
  } }
  { const int _e4 = seg_len;
  for (i = 1; i <= _e4; ++i) {
    ustargbm(i) = ustar(map_2d(1, i));
    rib_gb(i) = gradrinr(map_wth(1, i));
    z0m_eff_gb(i) = z0m_eff(map_2d(1, i));
    ftl(i, 1) = heat_flux_bl(map_w3(1, i));
    fqw(i, 1) = moist_flux_bl(map_w3(1, i));
    rhokh(i, 1) = rhokh_bl(map_w3(1, i));
    rhokm(i, 1) = rhokm_bl(map_wth(1, i));
  } }
  if (prog_tnuc) {
    throw std::runtime_error("bl_hoc_exp_code: lines 625-629 not ported (not run in the BOMEX reference)");
  }
  { const int _e5 = seg_len;
  for (i = 1; i <= _e5; ++i) {
    { const int _e6 = nlayers;
    for (k = 0; k <= _e6; ++k) {
      w(i, k) = w_in_wth((map_wth(1, i) + k));
      r_theta_levels(i, k) = (height_wth((map_wth(1, i) + k)) + planet_radius);
      p_theta_levels(i, k) = (p_zero * frpow((exner_in_wth((map_wth(1, i) + k))), ((1.0 / kappa))));
    } }
    { const int _e7 = nlayers;
    for (k = 1; k <= _e7; ++k) {
      exner_theta_levels(i, k) = exner_in_wth((map_wth(1, i) + k));
      theta(i, k) = theta_in_wth((map_wth(1, i) + k));
      rho_wet_tq(i, k) = wetrho_in_wth((map_wth(1, i) + k));
      p_rho_levels(i, k) = (p_zero * frpow((exner_in_w3(((map_w3(1, i) + k) - 1))), ((1.0 / kappa))));
      exner_rho_levels(i, k) = exner_in_w3(((map_w3(1, i) + k) - 1));
      u_p(i, k) = u_in_w3(((map_w3(1, i) + k) - 1));
      v_p(i, k) = v_in_w3(((map_w3(1, i) + k) - 1));
      r_rho_levels(i, k) = (height_w3(((map_w3(1, i) + k) - 1)) + planet_radius);
      z_rho(i, k) = (height_w3(((map_w3(1, i) + k) - 1)) - height_wth(map_wth(1, i)));
      z_theta(i, k) = (height_wth((map_wth(1, i) + k)) - height_wth(map_wth(1, i)));
      q(i, k) = m_v_n((map_wth(1, i) + k));
      qcl(i, k) = m_cl_n((map_wth(1, i) + k));
      qcf_conv(i, k) = m_ci_n((map_wth(1, i) + k));
      bulk_cf_conv(i, k) = cf_bulk((map_wth(1, i) + k));
      if (l_noice_in_turb) {
        qcf(i, k) = 0.0;
        bulk_cloud_fraction(i, k) = cf_liquid((map_wth(1, i) + k));
      } else {
        qcf(i, k) = m_ci_n((map_wth(1, i) + k));
        bulk_cloud_fraction(i, k) = cf_bulk((map_wth(1, i) + k));
      }
    } }
    { const int _e8 = (bl_levels + 1);
    for (k = 1; k <= _e8; ++k) {
      rho_mix(i, k) = rho_in_w3(((map_w3(1, i) + k) - 1));
    } }
    { const int _e9 = bl_levels;
    for (k = 1; k <= _e9; ++k) {
      temperature(i, k) = (theta_in_wth((map_wth(1, i) + k)) * exner_in_wth((map_wth(1, i) + k)));
      tl(i, k) = ((temperature(i, k) - (lcrcp * qcl(i, k))) - (lsrcp * qcf(i, k)));
      qw(i, k) = ((q(i, k) + qcl(i, k)) + qcf(i, k));
      rdz_charney_grid(i, k) = rdz_w3(((map_w3(1, i) + k) - 1));
      dtrdz_charney_grid(i, k) = (dtrdz_wth((map_wth(1, i) + k)) / rho_in_wth((map_wth(1, i) + k)));
      tke_trb(i, k) = tke_bl(((map_wth(1, i) + k) - 1));
    } }
    if ((bdy_tke != bdy_tke_deardorff)) {
      { const int _e10 = bl_levels;
      for (k = 1; k <= _e10; ++k) {
        tsq_trb(i, k) = tsq_bl(((map_wth(1, i) + k) - 1));
        qsq_trb(i, k) = qsq_bl(((map_wth(1, i) + k) - 1));
        cov_trb(i, k) = cov_bl(((map_wth(1, i) + k) - 1));
      } }
    }
    { const int _e11 = bl_levels;
    for (k = 2; k <= _e11; ++k) {
      rdz(i, k) = (1.0 / dz_wth(((map_wth(1, i) + k) - 1)));
    } }
    p_star(i) = p_theta_levels(i, 0);
    u_0_p(i) = sea_u_current(map_2d(1, i));
    v_0_p(i) = sea_v_current(map_2d(1, i));
    zh(i) = zh_2d(map_2d(1, i));
    zh_prev(i) = zh(i);
  } }
  if (shcu_buoy) {
    throw std::runtime_error("bl_hoc_exp_code: lines 718-720 not ported (not run in the BOMEX reference)");
  }
  if (smagorinsky) {
    { const int _e12 = seg_len;
    for (i = 1; i <= _e12; ++i) {
      delta_smag(i) = delta(map_wth(1, i));
      { const int _e13 = bl_levels;
      for (k = 1; k <= _e13; ++k) {
        shear_3d(i, k) = shear((map_wth(1, i) + k));
      } }
    } }
  }
  bl_diag.l_rhogamt = (!(rhogamt_bl.p == nullptr));
  bl_diag.l_rhogamq = (!(rhogamq_bl.p == nullptr));
  bl_diag.l_elm = (!(master_length.p == nullptr));
  bl_diag.l_tke_shr_prod = (!(tke_shr_prod.p == nullptr));
  bl_diag.l_tke_boy_prod = (!(tke_boy_prod.p == nullptr));
  bl_diag.l_tke_dissp = (!(tke_dissp.p == nullptr));
  bl_diag.l_sm = (!(sm25.p == nullptr));
  bl_diag.l_sh = (!(sh25.p == nullptr));
  bl_diag.l_dbdz = (!(dbdz.p == nullptr));
  bl_diag.l_dvdzm = (!(dvdzm.p == nullptr));
  alloc_bl_expl(bl_diag, true);
  bl_diag.l_gradrich = true;
  bl_diag.gradrich = A2<double>(1, seg_len, 1, bl_levels);
  for (int _i15 = bl_diag.gradrich.lb(2); _i15 <= bl_diag.gradrich.ub(2); ++_i15)
    for (int _i14 = bl_diag.gradrich.lb(1); _i14 <= bl_diag.gradrich.ub(1); ++_i14)
      bl_diag.gradrich(_i14, _i15) = 0.0;
  ::lfric::physics::buoy_tq(seg_len, bl_levels, p_theta_levels, temperature, q, qcf, qcl, bulk_cloud_fraction, bt, bq,
                            bt_cld, bq_cld, bt_gb, bq_gb, a_qs, a_dqsdt, dqsdt);  // hand
  if ((i_convection_vn == i_convection_vn_6a)) {
    l_cape_opt = ((((((((((cldbase_opt_dp == 3)) || ((cldbase_opt_md == 3))) || ((cldbase_opt_dp == 4))) || ((cldbase_opt_md == 4))) || ((cldbase_opt_dp == 5))) || ((cldbase_opt_md == 5))) || ((cldbase_opt_dp == 6))) || ((cldbase_opt_md == 6))));
  } else {
    l_cape_opt = false;
  }
  ap2_init_conv_diag(1, seg_len, ptr(ntml), ptr(ntpar), ptr(nlcl), ptr(cumulus), ptr(l_shallow), ptr(l_mid), ptr(delthvu), ptr(ql_ad), ptr(zhpar), ptr(dzh), ptr(qcl_inv_top), ptr(zlcl), ptr(zlcl_uv), ptr(conv_type), ptr(no_cumulus), ptr(w_max), ptr(w), l_cape_opt);
  for (int _i16 = 1; _i16 <= seg_len; ++_i16)
    qsat_lcl(_i16) = 0.0;
  conv_diag_6a(seg_len, 1, bl_levels, ptr(p_rho_levels), &p_theta_levels(1, 1), ptr(exner_rho_levels), ptr(rho_wet), ptr(rho_wet_tq), ptr(z_theta), ptr(z_rho), ptr(r_theta_levels), l_extra_call, ptr(no_cumulus), ptr(qcf_conv), &qcl(1, 1), ptr(bulk_cf_conv), ptr(p_star), &q(1, 1), ptr(theta), ptr(exner_theta_levels), ptr(u_p), ptr(v_p), ptr(u_0_p), ptr(v_0_p), ptr(tstar_land), ptr(tstar_sea), ptr(tstar_sice), ptr(z0msea), ptr(flux_e), ptr(flux_h), ptr(ustar_in), l_spec_z0, ptr(z0m_scm), ptr(z0h_scm), ptr(tstar), ptr(land_sea_mask), ptr(flandg), ptr(ice_fract), ptr(w), ptr(w_max), ptr(conv_prog_precip), ptr(g_ccp), ptr(h_ccp), ptr(ccp_strength), ptr(fb_surf), ptr(ustargbm), (*cm_tmp(nscmdpkgs)), ptr(l_scmdiags), ptr(zh), ptr(zhpar), ptr(dzh), ptr(qcl_inv_top), ptr(zlcl), ptr(zlcl_uv), ptr(delthvu), ptr(ql_ad), ptr(ntml), ptr(ntpar), ptr(nlcl), ptr(cumulus), ptr(l_shallow), ptr(l_congestus), ptr(l_congestus2), ptr(conv_type), ptr(cin_undilute), ptr(cape_undilute), ptr(wstar), ptr(wthvs), ptr(entrain_coef), ptr(qsat_lcl), error_code, ptr(tnuc_new), ptr(tnuc_nlcl_um));
  if (prog_tnuc) {
    throw std::runtime_error("bl_hoc_exp_code: lines 810-812 not ported (not run in the BOMEX reference)");
  }
  bdy_expl2_1a(bl_levels, ptr(p_theta_levels), land_field, ptr(land_index), ptr(u_p), ptr(v_p), ptr(u_0_p), ptr(v_0_p), ptr(p_star), ptr(p_rho_levels), ptr(rho_mix), ptr(rho_wet_tq), ptr(rdz), ptr(rdz_charney_grid), ptr(z_theta), ptr(z_rho), ptr(bt), ptr(bt_gb), ptr(bq_gb), ptr(flandg), ptr(rib_gb), ptr(sil_orog_land_gb), ptr(z0m_eff_gb), ptr(q), ptr(qcf), ptr(qcl), ptr(temperature), ptr(qw), ptr(tl), ptr(fb_surf), ptr(ustargbm), ptr(zh_prev), ptr(ho2r2_orog_gb), ptr(sd_orog), ptr(delta_smag), ptr(shear_3d), bl_diag, ptr(zh), ptr(ntml), ptr(ntpar), ptr(l_shallow), ptr(cumulus), ptr(fqw), ptr(ftl), ptr(rhokh), ptr(rhokm), ptr(tke_trb), ptr(tsq_trb), ptr(qsq_trb), ptr(cov_trb), ptr(zhpar_shcu), ptr(tau_fd_x), ptr(tau_fd_y), ptr(visc_m), ptr(visc_h), ptr(rhogamu), ptr(rhogamv), ptr(shallowc), ptr(cu_over_orog), ptr(bl_type_1), ptr(bl_type_2), ptr(bl_type_3), ptr(bl_type_4), ptr(bl_type_5), ptr(bl_type_6), ptr(bl_type_7), ptr(kent), ptr(we_lim), ptr(t_frac), ptr(zrzi), ptr(kent_dsc), ptr(we_lim_dsc), ptr(t_frac_dsc), ptr(zrzi_dsc), ptr(zhsc), ptr(ntdsc), ptr(nbdsc), ptr(wstar), ptr(wthvs), ptr(uw0), ptr(vw0), ptr(leonard_kl_tke));
  if (smagorinsky) {
    { const int _e17 = seg_len;
    for (i = 1; i <= _e17; ++i) {
      rhokm_mix(i, 1) = rhokm(i, 1);
    } }
    { const int _e18 = (bl_levels - 1);
    for (k = 2; k <= _e18; ++k) {
      { const int _e19 = seg_len;
      for (i = 1; i <= _e19; ++i) {
        weight1 = (z_theta(i, k) - z_theta(i, (k - 1)));
        weight2 = (z_theta(i, k) - z_rho(i, k));
        weight3 = (z_rho(i, k) - z_theta(i, (k - 1)));
        rhokm_mix(i, k) = ((((weight3 / weight1)) * rhokm(i, (k + 1))) + (((weight2 / weight1)) * rhokm(i, k)));
        rhokm_mix(i, k) = (rhokm_mix(i, k) * rdz_charney_grid(i, k));
      } }
    } }
    k = bl_levels;
    { const int _e20 = seg_len;
    for (i = 1; i <= _e20; ++i) {
      weight1 = (z_theta(i, k) - z_theta(i, (k - 1)));
      weight2 = (z_theta(i, k) - z_rho(i, k));
      rhokm_mix(i, k) = (((weight2 / weight1)) * rhokm(i, k));
      rhokm_mix(i, k) = (rhokm_mix(i, k) * rdz_charney_grid(i, k));
    } }
    if (fullstress) {
      { const int _e21 = bl_levels;
      for (k = 1; k <= _e21; ++k) {
        { const int _e22 = seg_len;
        for (i = 1; i <= _e22; ++i) {
          rhokm_mix(i, k) = (2.0 * rhokm_mix(i, k));
        } }
      } }
    }
    for (int _i23 = 1; _i23 <= seg_len; ++_i23)
      kent_dummy(_i23) = 2;
    for (int _i24 = 1; _i24 <= seg_len; ++_i24)
      zeroes_2d(_i24) = 0.0;
    for (int _i26 = 1; _i26 <= 3; ++_i26)
      for (int _i25 = 1; _i25 <= seg_len; ++_i25)
        zeroes_ent(_i25, _i26) = 0.0;
    { const int _e27 = bl_levels;
    for (k = 1; k <= _e27; ++k) {
      { const int _e28 = seg_len;
      for (i = 1; i <= _e28; ++i) {
        w_mixed(i, k) = w(i, k);
      } }
    } }
    {  // hand: line 903
      std::vector<double> alpha_cd_a(static_cast<std::size_t>(bl_levels), 0.0);
      for (int k2 = 1; k2 <= bl_levels; ++k2) alpha_cd_a[std::size_t(k2 - 1)] = bl_option_mod::alpha_cd(k2);
      tr_mix(&r_theta_levels(1, 0), &r_rho_levels(1, 1), atm_fields_bounds_mod::pdims, bl_levels, alpha_cd_a.data(),
             V2<double>{&rhokm_mix(1, 2), 1, seg_len, 1, bl_levels - 1}, V1<double>{&rhokm_mix(1, 1), 1, seg_len},
             dtrdz_charney_grid, zeroes_2d, zeroes_2d, kent_dummy, zeroes_ent, zeroes_ent, zeroes_ent, kent_dummy,
             zeroes_ent, zeroes_ent, zeroes_ent, zeroes_2d, zeroes_2d, z_rho, w_mixed, w_flux, surf_dep_flux);
    }
    { const int _e29 = bl_levels;
    for (k = 1; k <= _e29; ++k) {
      { const int _e30 = seg_len;
      for (i = 1; i <= _e30; ++i) {
        dw_bl((map_wth(1, i) + k)) = (w_mixed(i, k) - w(i, k));
      } }
    } }
  }
  { const int _e31 = seg_len;
  for (i = 1; i <= _e31; ++i) {
    surf_interp((map_surf(1, i) + 5)) = 0.0;
  } }
  { const int _e32 = bl_levels;
  for (k = 1; k <= _e32; ++k) {
    { const int _e33 = seg_len;
    for (i = 1; i <= _e33; ++i) {
      bq_bl(((map_wth(1, i) + k) - 1)) = bq_gb(i, k);
      bt_bl(((map_wth(1, i) + k) - 1)) = bt_gb(i, k);
      dtrdz_tq_bl((map_wth(1, i) + k)) = dtrdz_charney_grid(i, k);
    } }
  } }
  if ((formdrag == formdrag_dist_drag)) {
    { const int _e34 = bl_levels;
    for (k = 1; k <= _e34; ++k) {
      { const int _e35 = seg_len;
      for (i = 1; i <= _e35; ++i) {
        fd_taux(((map_w3(1, i) + k) - 1)) = tau_fd_x(i, k);
        fd_tauy(((map_w3(1, i) + k) - 1)) = tau_fd_y(i, k);
      } }
    } }
    { const int _e36 = seg_len;
    for (i = 1; i <= _e36; ++i) {
      { const int _e37 = nlayers;
      for (k = (bl_levels + 1); k <= _e37; ++k) {
        fd_taux(((map_w3(1, i) + k) - 1)) = 0.0;
        fd_tauy(((map_w3(1, i) + k) - 1)) = 0.0;
      } }
    } }
  }
  { const int _e38 = seg_len;
  for (i = 1; i <= _e38; ++i) {
    zh_2d(map_2d(1, i)) = zh(i);
    ntml_2d(map_2d(1, i)) = ntml(i);
    if (cumulus(i)) {
      cumulus_2d(map_2d(1, i)) = 1;
    } else {
      cumulus_2d(map_2d(1, i)) = 0;
    }
    z_lcl(map_2d(1, i)) = static_cast<double>(zlcl(i));
    inv_depth(map_2d(1, i)) = static_cast<double>(dzh(i));
    qcl_at_inv_top(map_2d(1, i)) = static_cast<double>(qcl_inv_top(i));
    if (l_shallow(i)) {
      shallow_flag(map_2d(1, i)) = 1;
    } else {
      shallow_flag(map_2d(1, i)) = 0;
    }
    uw0_flux(map_2d(1, i)) = uw0(i);
    vw0_flux(map_2d(1, i)) = vw0(i);
    lcl_height(map_2d(1, i)) = zlcl_uv(i);
    parcel_top(map_2d(1, i)) = zhpar(i);
    level_parcel_top(map_2d(1, i)) = ntpar(i);
    wstar_2d(map_2d(1, i)) = wstar(i);
    thv_flux(map_2d(1, i)) = wthvs(i);
    parcel_buoyancy(map_2d(1, i)) = delthvu(i);
    qsat_at_lcl(map_2d(1, i)) = qsat_lcl(i);
  } }
  { const int _e39 = bl_levels;
  for (k = 1; k <= _e39; ++k) {
    { const int _e40 = seg_len;
    for (i = 1; i <= _e40; ++i) {
      tke_bl(((map_wth(1, i) + k) - 1)) = tke_trb(i, k);
    } }
  } }
  if ((bdy_tke != bdy_tke_deardorff)) {
    { const int _e41 = bl_levels;
    for (k = 1; k <= _e41; ++k) {
      { const int _e42 = seg_len;
      for (i = 1; i <= _e42; ++i) {
        tsq_bl(((map_wth(1, i) + k) - 1)) = tsq_trb(i, k);
        qsq_bl(((map_wth(1, i) + k) - 1)) = qsq_trb(i, k);
        cov_bl(((map_wth(1, i) + k) - 1)) = cov_trb(i, k);
      } }
    } }
    if (leonard_tke) {
      { const int _e43 = bl_levels;
      for (k = 1; k <= _e43; ++k) {
        { const int _e44 = seg_len;
        for (i = 1; i <= _e44; ++i) {
          leonard_klm_tke((map_wth(1, i) + k)) = leonard_kl_tke(i, k, 2);
          leonard_klh_tke(((map_w3(1, i) + k) - 1)) = leonard_kl_tke(i, k, 1);
        } }
      } }
      { const int _e45 = seg_len;
      for (i = 1; i <= _e45; ++i) {
        leonard_klm_tke(map_wth(1, i)) = 0.0;
        { const int _e46 = nlayers;
        for (k = (bl_levels + 1); k <= _e46; ++k) {
          leonard_klm_tke((map_wth(1, i) + k)) = 0.0;
          leonard_klh_tke(((map_w3(1, i) + k) - 1)) = 0.0;
        } }
      } }
    }
  }
  if (shcu_buoy) {
    throw std::runtime_error("bl_hoc_exp_code: lines 1023-1025 not ported (not run in the BOMEX reference)");
  }
  { const int _e47 = seg_len;
  for (i = 1; i <= _e47; ++i) {
    gradrinr(map_wth(1, i)) = rib_gb(i);
  } }
  { const int _e48 = bl_levels;
  for (k = 2; k <= _e48; ++k) {
    { const int _e49 = seg_len;
    for (i = 1; i <= _e49; ++i) {
      rhokm_bl(((map_wth(1, i) + k) - 1)) = rhokm(i, k);
      rhokh_bl(((map_w3(1, i) + k) - 1)) = rhokh(i, k);
      moist_flux_bl(((map_w3(1, i) + k) - 1)) = fqw(i, k);
      heat_flux_bl(((map_w3(1, i) + k) - 1)) = ftl(i, k);
      gradrinr(((map_wth(1, i) + k) - 1)) = bl_diag.gradrich(i, k);
    } }
  } }
  { const int _e50 = bl_levels;
  for (k = 2; k <= _e50; ++k) {
    { const int _e51 = seg_len;
    for (i = 1; i <= _e51; ++i) {
      rhogamu_w3(((map_w3(1, i) + k) - 2)) = rhogamu(i, k);
      rhogamv_w3(((map_w3(1, i) + k) - 2)) = rhogamv(i, k);
    } }
  } }
  { const int _e52 = seg_len;
  for (i = 1; i <= _e52; ++i) {
    { const int _e53 = nlayers;
    for (k = bl_levels; k <= _e53; ++k) {
      rhogamu_w3(((map_w3(1, i) + k) - 1)) = 0.0;
      rhogamv_w3(((map_w3(1, i) + k) - 1)) = 0.0;
    } }
  } }
  { const int _e54 = seg_len;
  for (i = 1; i <= _e54; ++i) {
    bl_type_ind((map_bl(1, i) + 0)) = static_cast<int>(bl_type_1(i));
    bl_type_ind((map_bl(1, i) + 1)) = static_cast<int>(bl_type_2(i));
    bl_type_ind((map_bl(1, i) + 2)) = static_cast<int>(bl_type_3(i));
    bl_type_ind((map_bl(1, i) + 3)) = static_cast<int>(bl_type_4(i));
    bl_type_ind((map_bl(1, i) + 4)) = static_cast<int>(bl_type_5(i));
    bl_type_ind((map_bl(1, i) + 5)) = static_cast<int>(bl_type_6(i));
    bl_type_ind((map_bl(1, i) + 6)) = static_cast<int>(bl_type_7(i));
  } }
  if (smagorinsky) {
    { const int _e55 = seg_len;
    for (i = 1; i <= _e55; ++i) {
      visc_m_blend(map_wth(1, i)) = visc_m(i, 1);
      visc_h_blend(map_wth(1, i)) = visc_h(i, 1);
    } }
    { const int _e56 = (bl_levels - 1);
    for (k = 1; k <= _e56; ++k) {
      { const int _e57 = seg_len;
      for (i = 1; i <= _e57; ++i) {
        visc_m_blend((map_wth(1, i) + k)) = visc_m(i, k);
        visc_h_blend((map_wth(1, i) + k)) = visc_h(i, k);
      } }
    } }
    { const int _e58 = seg_len;
    for (i = 1; i <= _e58; ++i) {
      visc_m_blend((map_wth(1, i) + bl_levels)) = visc_m(i, (bl_levels - 1));
      visc_h_blend((map_wth(1, i) + bl_levels)) = visc_h(i, (bl_levels - 1));
    } }
    { const int _e59 = seg_len;
    for (i = 1; i <= _e59; ++i) {
      { const int _e60 = nlayers;
      for (k = (bl_levels + 1); k <= _e60; ++k) {
        visc_m_blend((map_wth(1, i) + k)) = 0.0;
        visc_h_blend((map_wth(1, i) + k)) = 0.0;
      } }
    } }
  }
  if ((!(rhogamu_bl.p == nullptr))) {
    throw std::runtime_error("bl_hoc_exp_code: lines 1092-1102 not ported (not run in the BOMEX reference)");
  }
  if ((!(rhogamv_bl.p == nullptr))) {
    throw std::runtime_error("bl_hoc_exp_code: lines 1106-1116 not ported (not run in the BOMEX reference)");
  }
  if ((!(rhogamt_bl.p == nullptr))) {
    throw std::runtime_error("bl_hoc_exp_code: lines 1120-1130 not ported (not run in the BOMEX reference)");
  }
  if ((!(rhogamq_bl.p == nullptr))) {
    throw std::runtime_error("bl_hoc_exp_code: lines 1134-1144 not ported (not run in the BOMEX reference)");
  }
  if ((!(tke_shr_prod.p == nullptr))) {
    throw std::runtime_error("bl_hoc_exp_code: lines 1148-1158 not ported (not run in the BOMEX reference)");
  }
  if ((!(tke_boy_prod.p == nullptr))) {
    throw std::runtime_error("bl_hoc_exp_code: lines 1162-1172 not ported (not run in the BOMEX reference)");
  }
  if ((!(tke_dissp.p == nullptr))) {
    throw std::runtime_error("bl_hoc_exp_code: lines 1176-1186 not ported (not run in the BOMEX reference)");
  }
  if ((!(master_length.p == nullptr))) {
    throw std::runtime_error("bl_hoc_exp_code: lines 1190-1202 not ported (not run in the BOMEX reference)");
  }
  if ((!(sm25.p == nullptr))) {
    throw std::runtime_error("bl_hoc_exp_code: lines 1206-1216 not ported (not run in the BOMEX reference)");
  }
  if ((!(sh25.p == nullptr))) {
    throw std::runtime_error("bl_hoc_exp_code: lines 1220-1230 not ported (not run in the BOMEX reference)");
  }
  if ((!(dbdz.p == nullptr))) {
    throw std::runtime_error("bl_hoc_exp_code: lines 1234-1244 not ported (not run in the BOMEX reference)");
  }
  if ((!(dvdzm.p == nullptr))) {
    throw std::runtime_error("bl_hoc_exp_code: lines 1248-1258 not ported (not run in the BOMEX reference)");
  }
  dealloc_bl_expl(bl_diag);
  bl_diag.gradrich = decltype(bl_diag.gradrich)();
  land_index = decltype(land_index)();
  sd_orog = decltype(sd_orog)();
  ho2r2_orog_gb = decltype(ho2r2_orog_gb)();
  sil_orog_land_gb = decltype(sil_orog_land_gb)();
}

}  // namespace lfric::physics::hoc
