// conv_diag-6a (HoC boundary layer and Smith cloud), ported from the preprocessed Fortran by hoc/f2c/f2c.py
#include "science/physics_schemes/hoc/gen/conv_diag-6a.hpp"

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
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/hoc/modules/missing_data_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"

namespace lfric::physics::hoc {

// conv_diag_6a (conv_diag-6a.f90 lines 33-627)
void conv_diag_6a(int row_length, int rows, int bl_levels, double* p_p, double* p_theta_lev_p, double* exner_rho_p, double* rho_only_p, double* rho_theta_p, double* z_full_p, double* z_half_p, double* r_theta_levels_p, lg l_extra_call, lg* no_cumulus_p, double* qcf_p, double* qcl_p, double* cloud_fraction_p, double* pstar_p, double* q_p, double* theta_p, double* exner_theta_levels_p, double* u_p_p, double* v_p_p, double* u_0_p_p, double* v_0_p_p, double* tstar_land_p, double* tstar_sea_p, double* tstar_sice_p, double* z0msea_p, double* flux_e_p, double* flux_h_p, double* ustar_in_p, lg l_spec_z0, double* z0m_scm_p, double* z0h_scm_p, double* tstar_p, lg* land_mask_p, double* frac_land_p, double* ice_fract_p, double* w_copy_p, double* w_max_p, double* conv_prog_precip_p, double* g_ccp_p, double* h_ccp_p, double* ccp_strength_p, double* fb_surf_p, double* ustar_p, int& nscmdpkgs, lg* l_scmdiags_p, double* zh_p, double* zhpar_p, double* dzh_p, double* qcl_inv_top_p, double* z_lcl_p, double* z_lcl_uv_p, double* delthvu_p, double* ql_ad_p, int* ntml_p, int* ntpar_p, int* nlcl_p, lg* cumulus_p, lg* l_shallow_p, lg* l_congestus_p, lg* l_congestus2_p, int* conv_type_p, double* cin_p, double* cape_p, double* wstar_p, double* wthvs_p, double* entrain_coef_p, double* qsat_lcl_p, int& error_code, double* tnuc_new_p, double* tnuc_nlcl_p) {
  using atm_fields_bounds_mod::pdims;
  using atm_fields_bounds_mod::pdims_s;
  using atm_fields_bounds_mod::tdims_s;
  using atm_fields_bounds_mod::tdims;
  using atm_fields_bounds_mod::wdims;
  using atm_fields_bounds_mod::tdims_l;
  using bl_option_mod::one_third;
  using bl_option_mod::zero;
  using bl_option_mod::one;
  using cv_run_mod::l_jules_flux;
  const auto& g = planet_constants_mod::g_bl;
  const auto& c_virtual = planet_constants_mod::c_virtual_bl;
  using missing_data_mod::rmdi;
  using mphys_inputs_mod::l_progn_tnuc;
  V3<double> p{p_p, pdims_s.i_start, (pdims_s.i_end) - (pdims_s.i_start) + 1, pdims_s.j_start, (pdims_s.j_end) - (pdims_s.j_start) + 1, pdims_s.k_start, (pdims_s.k_end) - (pdims_s.k_start) + 1};
  V3<double> p_theta_lev{p_theta_lev_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> exner_rho{exner_rho_p, pdims_s.i_start, (pdims_s.i_end) - (pdims_s.i_start) + 1, pdims_s.j_start, (pdims_s.j_end) - (pdims_s.j_start) + 1, pdims_s.k_start, (pdims_s.k_end) - (pdims_s.k_start) + 1};
  V3<double> rho_only{rho_only_p, 1, (row_length), 1, (rows), 1, (tdims.k_end) - (1) + 1};
  V3<double> rho_theta{rho_theta_p, 1, (row_length), 1, (rows), 1, ((tdims.k_end - 1)) - (1) + 1};
  V3<double> z_full{z_full_p, 1, (row_length), 1, (rows), 1, (tdims.k_end) - (1) + 1};
  V3<double> z_half{z_half_p, 1, (row_length), 1, (rows), 1, (tdims.k_end) - (1) + 1};
  V3<double> r_theta_levels{r_theta_levels_p, tdims_l.i_start, (tdims_l.i_end) - (tdims_l.i_start) + 1, tdims_l.j_start, (tdims_l.j_end) - (tdims_l.j_start) + 1, 0, (tdims.k_end) - (0) + 1};
  V2<lg> no_cumulus{no_cumulus_p, 1, (row_length), 1, (rows)};
  V3<double> qcf{qcf_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> qcl{qcl_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> cloud_fraction{cloud_fraction_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V2<double> pstar{pstar_p, 1, (row_length), 1, (rows)};
  V3<double> q{q_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> theta{theta_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> exner_theta_levels{exner_theta_levels_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V2<double> u_p{u_p_p, 1, (row_length), 1, (rows)};
  V2<double> v_p{v_p_p, 1, (row_length), 1, (rows)};
  V2<double> u_0_p{u_0_p_p, 1, (row_length), 1, (rows)};
  V2<double> v_0_p{v_0_p_p, 1, (row_length), 1, (rows)};
  V2<double> tstar_land{tstar_land_p, 1, (row_length), 1, (rows)};
  V2<double> tstar_sea{tstar_sea_p, 1, (row_length), 1, (rows)};
  V2<double> tstar_sice{tstar_sice_p, 1, (row_length), 1, (rows)};
  V2<double> z0msea{z0msea_p, 1, (row_length), 1, (rows)};
  V2<double> flux_e{flux_e_p, 1, (row_length), 1, (rows)};
  V2<double> flux_h{flux_h_p, 1, (row_length), 1, (rows)};
  V2<double> ustar_in{ustar_in_p, 1, (row_length), 1, (rows)};
  V2<double> z0m_scm{z0m_scm_p, 1, (row_length), 1, (rows)};
  V2<double> z0h_scm{z0h_scm_p, 1, (row_length), 1, (rows)};
  V2<double> tstar{tstar_p, 1, (row_length), 1, (rows)};
  V2<lg> land_mask{land_mask_p, 1, (row_length), 1, (rows)};
  V2<double> frac_land{frac_land_p, pdims_s.i_start, (pdims_s.i_end) - (pdims_s.i_start) + 1, pdims_s.j_start, (pdims_s.j_end) - (pdims_s.j_start) + 1};
  V2<double> ice_fract{ice_fract_p, 1, (row_length), 1, (rows)};
  V3<double> w_copy{w_copy_p, wdims.i_start, (wdims.i_end) - (wdims.i_start) + 1, wdims.j_start, (wdims.j_end) - (wdims.j_start) + 1, 0, (wdims.k_end) - (0) + 1};
  V2<double> w_max{w_max_p, 1, (row_length), 1, (rows)};
  V3<double> conv_prog_precip{conv_prog_precip_p, tdims_s.i_start, (tdims_s.i_end) - (tdims_s.i_start) + 1, tdims_s.j_start, (tdims_s.j_end) - (tdims_s.j_start) + 1, tdims_s.k_start, (tdims_s.k_end) - (tdims_s.k_start) + 1};
  V2<double> g_ccp{g_ccp_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  V2<double> h_ccp{h_ccp_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  V2<double> ccp_strength{ccp_strength_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  V2<double> fb_surf{fb_surf_p, 1, (row_length), 1, (rows)};
  V2<double> ustar{ustar_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1};
  V1<lg> l_scmdiags{l_scmdiags_p, 1};
  V2<double> zh{zh_p, 1, (row_length), 1, (rows)};
  V2<double> zhpar{zhpar_p, 1, (row_length), 1, (rows)};
  V2<double> dzh{dzh_p, 1, (row_length), 1, (rows)};
  V2<double> qcl_inv_top{qcl_inv_top_p, 1, (row_length), 1, (rows)};
  V2<double> z_lcl{z_lcl_p, 1, (row_length), 1, (rows)};
  V2<double> z_lcl_uv{z_lcl_uv_p, 1, (row_length), 1, (rows)};
  V2<double> delthvu{delthvu_p, 1, (row_length), 1, (rows)};
  V2<double> ql_ad{ql_ad_p, 1, (row_length), 1, (rows)};
  V2<int> ntml{ntml_p, 1, (row_length), 1, (rows)};
  V2<int> ntpar{ntpar_p, 1, (row_length), 1, (rows)};
  V2<int> nlcl{nlcl_p, 1, (row_length), 1, (rows)};
  V2<lg> cumulus{cumulus_p, 1, (row_length), 1, (rows)};
  V2<lg> l_shallow{l_shallow_p, 1, (row_length), 1, (rows)};
  V2<lg> l_congestus{l_congestus_p, 1, (row_length), 1, (rows)};
  V2<lg> l_congestus2{l_congestus2_p, 1, (row_length), 1, (rows)};
  V2<int> conv_type{conv_type_p, 1, (row_length), 1, (rows)};
  V2<double> cin{cin_p, 1, (row_length), 1, (rows)};
  V2<double> cape{cape_p, 1, (row_length), 1, (rows)};
  V2<double> wstar{wstar_p, 1, (row_length), 1, (rows)};
  V2<double> wthvs{wthvs_p, 1, (row_length), 1, (rows)};
  V2<double> entrain_coef{entrain_coef_p, 1, (row_length), 1, (rows)};
  V2<double> qsat_lcl{qsat_lcl_p, 1, (row_length), 1, (rows)};
  V3<double> tnuc_new{tnuc_new_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V2<double> tnuc_nlcl{tnuc_nlcl_p, 1, (row_length), 1, (rows)};
  const std::string routinename = "CONV_DIAG_6A";
  const int zhook_in = 0;
  const int zhook_out = 1;
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int ii = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int nunstable = uninit_value<int>();
  [[maybe_unused]] A2<int> ntml_copy(1, row_length, 1, rows);
  [[maybe_unused]] A1<int> index_i(1, (row_length * rows));
  [[maybe_unused]] A1<int> index_j(1, (row_length * rows));
  [[maybe_unused]] A1<double> tv1_sd(1, (row_length * rows));
  [[maybe_unused]] A1<double> bl_vscale2(1, (row_length * rows));
  [[maybe_unused]] A1<double> frac_land_c(1, (row_length * rows));
  [[maybe_unused]] double w_m = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  error_code = 0;
  if ((((bl_levels < 1) || (rows < 1)) || (tdims.k_end < 1))) {
    error_code = 1;
    return;
  }
  if (l_extra_call) {
    throw std::runtime_error("conv_diag_6a: lines 437-443 not ported (not run in the BOMEX reference)");
  }
  { const int _e1 = rows;
  for (j = 1; j <= _e1; ++j) {
    { const int _e2 = row_length;
    for (i = 1; i <= _e2; ++i) {
      cumulus(i, j) = false;
      l_shallow(i, j) = false;
      l_congestus(i, j) = false;
      l_congestus2(i, j) = false;
      conv_type(i, j) = 0;
      ntml(i, j) = 1;
      nlcl(i, j) = 1;
      ntpar(i, j) = 1;
      delthvu(i, j) = zero;
      ql_ad(i, j) = zero;
      cape(i, j) = zero;
      cin(i, j) = zero;
      z_lcl(i, j) = zero;
      zhpar(i, j) = zero;
      dzh(i, j) = rmdi;
      qcl_inv_top(i, j) = zero;
      z_lcl_uv(i, j) = z_full(i, j, nlcl(i, j));
      entrain_coef(i, j) = (-99.0);
    } }
  } }
  if (l_jules_flux) {
    ii = 0;
    { const int _e3 = rows;
    for (j = 1; j <= _e3; ++j) {
      { const int _e4 = row_length;
      for (i = 1; i <= _e4; ++i) {
        if ((fb_surf(i, j) > zero)) {
          ii = (ii + 1);
          w_m = frpow(((((0.25 * zh(i, j)) * fb_surf(i, j)) + ((ustar(i, j) * ustar(i, j)) * ustar(i, j)))), one_third);
          tv1_sd(ii) = ((theta(i, j, 1) * ((((one + (c_virtual * q(i, j, 1))) - qcl(i, j, 1)) - qcf(i, j, 1)))) * (((1.93 * fb_surf(i, j)) / ((w_m * g)))));
          bl_vscale2(ii) = fmax2(0.01, (((2.5 * 2.52) * w_m) * w_m));
        }
      } }
    } }
  } else {
  }
  nunstable = 0;
  { const int _e5 = rows;
  for (j = 1; j <= _e5; ++j) {
    { const int _e6 = row_length;
    for (i = 1; i <= _e6; ++i) {
      if ((fb_surf(i, j) > zero)) {
        nunstable = (nunstable + 1);
        index_i(nunstable) = i;
        index_j(nunstable) = j;
      }
    } }
  } }
  if ((nunstable > 0)) {
    throw std::runtime_error("conv_diag_6a: lines 528-563 not ported (not run in the BOMEX reference)");
  } else {
    { const int _e7 = rows;
    for (j = 1; j <= _e7; ++j) {
      { const int _e8 = row_length;
      for (i = 1; i <= _e8; ++i) {
        zh(i, j) = z_half(i, j, 2);
      } }
    } }
  }
  if (l_progn_tnuc) {
    throw std::runtime_error("conv_diag_6a: lines 578-582 not ported (not run in the BOMEX reference)");
  }
  if (l_extra_call) {
    throw std::runtime_error("conv_diag_6a: lines 590-612 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics::hoc
