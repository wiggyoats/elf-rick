// calc_conv_incs (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/calc_conv_incs.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/atm_fields_bounds_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_um_namelist_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/pc2_constants_mod.hpp"
#include "science/physics_schemes/um/modules/timestep_mod.hpp"
#include "science/physics_schemes/comorph/modules/calc_conv_incs_mod.hpp"

namespace lfric::physics::cm {

// calc_conv_incs (calc_conv_incs.f90 lines 37-515)
void calc_conv_incs(int i_call, double* z_theta_p, double* z_rho_p, double* u_p_p, double* v_p_p, double* ustar_p_p, double* vstar_p_p, double* w_p, double* w_work_p, double* u_th_n_p, double* v_th_n_p, double* u_th_np1_p, double* v_th_np1_p, double* theta_star_p, double* q_star_p, double* qcl_star_p, double* qcf_star_p, double* qcf2_star_p, double* qrain_star_p, double* qgraup_star_p, double* cf_liquid_star_p, double* cf_frozen_star_p, double* bulk_cf_star_p, double* dubydt_pout_p, double* dvbydt_pout_p, double* r_w_p, double* theta_inc_p, double* q_inc_p, double* qcl_inc_p, double* qcf_inc_p, double* qcf2_inc_p, double* qrain_inc_p, double* qgraup_inc_p, double* cf_liquid_inc_p, double* cf_frozen_inc_p, double* bulk_cf_inc_p) {
  using atm_fields_bounds_mod::tdims;
  using atm_fields_bounds_mod::pdims;
  using atm_fields_bounds_mod::pdims_s;
  using atm_fields_bounds_mod::wdims;
  using atm_fields_bounds_mod::wdims_s;
  using comorph_um_namelist_mod::l_conv_inc_w;
  using mphys_inputs_mod::l_mcr_qcf2;
  using mphys_inputs_mod::l_mcr_qrain;
  using mphys_inputs_mod::l_mcr_qgraup;
  using cloud_inputs_mod::i_cld_vn;
  using pc2_constants_mod::i_cld_pc2;
  using timestep_mod::recip_timestep;
  using calc_conv_incs_mod::i_call_save_before_conv;
  using calc_conv_incs_mod::i_call_diff_to_get_incs;
  V3<double> z_theta{z_theta_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> z_rho{z_rho_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, pdims.k_start, (pdims.k_end) - (pdims.k_start) + 1};
  V3<double> u_p{u_p_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, pdims.k_start, (pdims.k_end) - (pdims.k_start) + 1};
  V3<double> v_p{v_p_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, pdims.k_start, (pdims.k_end) - (pdims.k_start) + 1};
  V3<double> ustar_p{ustar_p_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, pdims.k_start, (pdims.k_end) - (pdims.k_start) + 1};
  V3<double> vstar_p{vstar_p_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, pdims.k_start, (pdims.k_end) - (pdims.k_start) + 1};
  V3<double> w{w_p, wdims_s.i_start, (wdims_s.i_end) - (wdims_s.i_start) + 1, wdims_s.j_start, (wdims_s.j_end) - (wdims_s.j_start) + 1, wdims_s.k_start, (wdims_s.k_end) - (wdims_s.k_start) + 1};
  V3<double> w_work{w_work_p, wdims.i_start, (wdims.i_end) - (wdims.i_start) + 1, wdims.j_start, (wdims.j_end) - (wdims.j_start) + 1, 1, (wdims.k_end) - (1) + 1};
  V3<double> u_th_n{u_th_n_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, ((tdims.k_end - 1)) - (1) + 1};
  V3<double> v_th_n{v_th_n_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, ((tdims.k_end - 1)) - (1) + 1};
  V3<double> u_th_np1{u_th_np1_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, ((tdims.k_end - 1)) - (1) + 1};
  V3<double> v_th_np1{v_th_np1_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, ((tdims.k_end - 1)) - (1) + 1};
  V3<double> theta_star{theta_star_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> q_star{q_star_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> qcl_star{qcl_star_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> qcf_star{qcf_star_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> qcf2_star{qcf2_star_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> qrain_star{qrain_star_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> qgraup_star{qgraup_star_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> cf_liquid_star{cf_liquid_star_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> cf_frozen_star{cf_frozen_star_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> bulk_cf_star{bulk_cf_star_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> dubydt_pout{dubydt_pout_p, pdims_s.i_start, (pdims_s.i_end) - (pdims_s.i_start) + 1, pdims_s.j_start, (pdims_s.j_end) - (pdims_s.j_start) + 1, pdims_s.k_start, (pdims_s.k_end) - (pdims_s.k_start) + 1};
  V3<double> dvbydt_pout{dvbydt_pout_p, pdims_s.i_start, (pdims_s.i_end) - (pdims_s.i_start) + 1, pdims_s.j_start, (pdims_s.j_end) - (pdims_s.j_start) + 1, pdims_s.k_start, (pdims_s.k_end) - (pdims_s.k_start) + 1};
  V3<double> r_w{r_w_p, wdims.i_start, (wdims.i_end) - (wdims.i_start) + 1, wdims.j_start, (wdims.j_end) - (wdims.j_start) + 1, 1, (wdims.k_end) - (1) + 1};
  V3<double> theta_inc{theta_inc_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> q_inc{q_inc_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> qcl_inc{qcl_inc_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> qcf_inc{qcf_inc_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> qcf2_inc{qcf2_inc_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> qrain_inc{qrain_inc_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> qgraup_inc{qgraup_inc_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> cf_liquid_inc{cf_liquid_inc_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> cf_frozen_inc{cf_frozen_inc_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> bulk_cf_inc{bulk_cf_inc_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  [[maybe_unused]] double interp = uninit_value<double>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  { const auto _c1 = i_call;
  if (_c1 == i_call_save_before_conv) {
    { const int _e2 = (tdims.k_end - 1);
    for (k = 1; k <= _e2; ++k) {
      { const int _e3 = tdims.j_end;
      for (j = tdims.j_start; j <= _e3; ++j) {
        { const int _e4 = tdims.i_end;
        for (i = tdims.i_start; i <= _e4; ++i) {
          interp = (((z_theta(i, j, k) - z_rho(i, j, k))) / ((z_rho(i, j, (k + 1)) - z_rho(i, j, k))));
          u_th_n(i, j, k) = ((((1.0 - interp)) * u_p(i, j, k)) + (interp * u_p(i, j, (k + 1))));
          v_th_n(i, j, k) = ((((1.0 - interp)) * v_p(i, j, k)) + (interp * v_p(i, j, (k + 1))));
          u_th_np1(i, j, k) = ((((1.0 - interp)) * ustar_p(i, j, k)) + (interp * ustar_p(i, j, (k + 1))));
          v_th_np1(i, j, k) = ((((1.0 - interp)) * vstar_p(i, j, k)) + (interp * vstar_p(i, j, (k + 1))));
        } }
      } }
    } }
    { const int _e5 = wdims.k_end;
    for (k = 1; k <= _e5; ++k) {
      { const int _e6 = wdims.j_end;
      for (j = wdims.j_start; j <= _e6; ++j) {
        { const int _e7 = wdims.i_end;
        for (i = wdims.i_start; i <= _e7; ++i) {
          w_work(i, j, k) = w(i, j, k);
        } }
      } }
    } }
    { const int _e8 = tdims.k_end;
    for (k = 1; k <= _e8; ++k) {
      { const int _e9 = tdims.j_end;
      for (j = tdims.j_start; j <= _e9; ++j) {
        { const int _e10 = tdims.i_end;
        for (i = tdims.i_start; i <= _e10; ++i) {
          theta_inc(i, j, k) = theta_star(i, j, k);
          q_inc(i, j, k) = q_star(i, j, k);
          qcl_inc(i, j, k) = qcl_star(i, j, k);
          qcf_inc(i, j, k) = qcf_star(i, j, k);
        } }
      } }
    } }
    if (l_mcr_qcf2) {
      { const int _e11 = tdims.k_end;
      for (k = 1; k <= _e11; ++k) {
        { const int _e12 = tdims.j_end;
        for (j = tdims.j_start; j <= _e12; ++j) {
          { const int _e13 = tdims.i_end;
          for (i = tdims.i_start; i <= _e13; ++i) {
            qcf2_inc(i, j, k) = qcf2_star(i, j, k);
          } }
        } }
      } }
    }
    if (l_mcr_qrain) {
      { const int _e14 = tdims.k_end;
      for (k = 1; k <= _e14; ++k) {
        { const int _e15 = tdims.j_end;
        for (j = tdims.j_start; j <= _e15; ++j) {
          { const int _e16 = tdims.i_end;
          for (i = tdims.i_start; i <= _e16; ++i) {
            qrain_inc(i, j, k) = qrain_star(i, j, k);
          } }
        } }
      } }
    }
    if (l_mcr_qgraup) {
      { const int _e17 = tdims.k_end;
      for (k = 1; k <= _e17; ++k) {
        { const int _e18 = tdims.j_end;
        for (j = tdims.j_start; j <= _e18; ++j) {
          { const int _e19 = tdims.i_end;
          for (i = tdims.i_start; i <= _e19; ++i) {
            qgraup_inc(i, j, k) = qgraup_star(i, j, k);
          } }
        } }
      } }
    }
    if ((i_cld_vn == i_cld_pc2)) {
      { const int _e20 = tdims.k_end;
      for (k = 1; k <= _e20; ++k) {
        { const int _e21 = tdims.j_end;
        for (j = tdims.j_start; j <= _e21; ++j) {
          { const int _e22 = tdims.i_end;
          for (i = tdims.i_start; i <= _e22; ++i) {
            cf_liquid_inc(i, j, k) = cf_liquid_star(i, j, k);
            cf_frozen_inc(i, j, k) = cf_frozen_star(i, j, k);
            bulk_cf_inc(i, j, k) = bulk_cf_star(i, j, k);
          } }
        } }
      } }
    }
  }
  else if (_c1 == i_call_diff_to_get_incs) {
    { const int _e23 = (tdims.k_end - 1);
    for (k = 1; k <= _e23; ++k) {
      { const int _e24 = tdims.j_end;
      for (j = tdims.j_start; j <= _e24; ++j) {
        { const int _e25 = tdims.i_end;
        for (i = tdims.i_start; i <= _e25; ++i) {
          interp = (((z_theta(i, j, k) - z_rho(i, j, k))) / ((z_rho(i, j, (k + 1)) - z_rho(i, j, k))));
          u_th_np1(i, j, k) = (u_th_np1(i, j, k) - (((((1.0 - interp)) * ustar_p(i, j, k)) + (interp * ustar_p(i, j, (k + 1))))));
          v_th_np1(i, j, k) = (v_th_np1(i, j, k) - (((((1.0 - interp)) * vstar_p(i, j, k)) + (interp * vstar_p(i, j, (k + 1))))));
        } }
      } }
    } }
    { const int _e26 = (pdims.k_end - 1);
    for (k = 2; k <= _e26; ++k) {
      { const int _e27 = pdims.j_end;
      for (j = pdims.j_start; j <= _e27; ++j) {
        { const int _e28 = pdims.i_end;
        for (i = pdims.i_start; i <= _e28; ++i) {
          interp = (((z_rho(i, j, k) - z_theta(i, j, (k - 1)))) / ((z_theta(i, j, k) - z_theta(i, j, (k - 1)))));
          dubydt_pout(i, j, k) = ((((1.0 - interp)) * u_th_np1(i, j, (k - 1))) + (interp * u_th_np1(i, j, k)));
          dvbydt_pout(i, j, k) = ((((1.0 - interp)) * v_th_np1(i, j, (k - 1))) + (interp * v_th_np1(i, j, k)));
        } }
      } }
    } }
    { const int _e29 = pdims.j_end;
    for (j = pdims.j_start; j <= _e29; ++j) {
      { const int _e30 = pdims.i_end;
      for (i = pdims.i_start; i <= _e30; ++i) {
        dubydt_pout(i, j, 1) = u_th_np1(i, j, 1);
        dvbydt_pout(i, j, 1) = v_th_np1(i, j, 1);
      } }
    } }
    k = pdims.k_end;
    { const int _e31 = pdims.j_end;
    for (j = pdims.j_start; j <= _e31; ++j) {
      { const int _e32 = pdims.i_end;
      for (i = pdims.i_start; i <= _e32; ++i) {
        interp = (((z_rho(i, j, k) - z_theta(i, j, (k - 1)))) / ((z_theta(i, j, k) - z_theta(i, j, (k - 1)))));
        dubydt_pout(i, j, k) = (((1.0 - interp)) * u_th_np1(i, j, (k - 1)));
        dvbydt_pout(i, j, k) = (((1.0 - interp)) * v_th_np1(i, j, (k - 1)));
      } }
    } }
    { const int _e33 = pdims.k_end;
    for (k = 1; k <= _e33; ++k) {
      { const int _e34 = pdims.j_end;
      for (j = pdims.j_start; j <= _e34; ++j) {
        { const int _e35 = pdims.i_end;
        for (i = pdims.i_start; i <= _e35; ++i) {
          dubydt_pout(i, j, k) = (dubydt_pout(i, j, k) * recip_timestep);
          dvbydt_pout(i, j, k) = (dvbydt_pout(i, j, k) * recip_timestep);
        } }
      } }
    } }
    if (l_conv_inc_w) {
      { const int _e36 = wdims.k_end;
      for (k = 1; k <= _e36; ++k) {
        { const int _e37 = wdims.j_end;
        for (j = wdims.j_start; j <= _e37; ++j) {
          { const int _e38 = wdims.i_end;
          for (i = wdims.i_start; i <= _e38; ++i) {
            r_w(i, j, k) = (r_w(i, j, k) + ((w_work(i, j, k) - w(i, j, k))));
          } }
        } }
      } }
    }
    { const int _e39 = tdims.k_end;
    for (k = 1; k <= _e39; ++k) {
      { const int _e40 = tdims.j_end;
      for (j = tdims.j_start; j <= _e40; ++j) {
        { const int _e41 = tdims.i_end;
        for (i = tdims.i_start; i <= _e41; ++i) {
          theta_inc(i, j, k) = (theta_star(i, j, k) - theta_inc(i, j, k));
          q_inc(i, j, k) = (q_star(i, j, k) - q_inc(i, j, k));
          qcl_inc(i, j, k) = (qcl_star(i, j, k) - qcl_inc(i, j, k));
          qcf_inc(i, j, k) = (qcf_star(i, j, k) - qcf_inc(i, j, k));
        } }
      } }
    } }
    if (l_mcr_qcf2) {
      { const int _e42 = tdims.k_end;
      for (k = 1; k <= _e42; ++k) {
        { const int _e43 = tdims.j_end;
        for (j = tdims.j_start; j <= _e43; ++j) {
          { const int _e44 = tdims.i_end;
          for (i = tdims.i_start; i <= _e44; ++i) {
            qcf2_inc(i, j, k) = (qcf2_star(i, j, k) - qcf2_inc(i, j, k));
          } }
        } }
      } }
    }
    if (l_mcr_qrain) {
      { const int _e45 = tdims.k_end;
      for (k = 1; k <= _e45; ++k) {
        { const int _e46 = tdims.j_end;
        for (j = tdims.j_start; j <= _e46; ++j) {
          { const int _e47 = tdims.i_end;
          for (i = tdims.i_start; i <= _e47; ++i) {
            qrain_inc(i, j, k) = (qrain_star(i, j, k) - qrain_inc(i, j, k));
          } }
        } }
      } }
    }
    if (l_mcr_qgraup) {
      { const int _e48 = tdims.k_end;
      for (k = 1; k <= _e48; ++k) {
        { const int _e49 = tdims.j_end;
        for (j = tdims.j_start; j <= _e49; ++j) {
          { const int _e50 = tdims.i_end;
          for (i = tdims.i_start; i <= _e50; ++i) {
            qgraup_inc(i, j, k) = (qgraup_star(i, j, k) - qgraup_inc(i, j, k));
          } }
        } }
      } }
    }
    if ((i_cld_vn == i_cld_pc2)) {
      { const int _e51 = tdims.k_end;
      for (k = 1; k <= _e51; ++k) {
        { const int _e52 = tdims.j_end;
        for (j = tdims.j_start; j <= _e52; ++j) {
          { const int _e53 = tdims.i_end;
          for (i = tdims.i_start; i <= _e53; ++i) {
            cf_liquid_inc(i, j, k) = (cf_liquid_star(i, j, k) - cf_liquid_inc(i, j, k));
            cf_frozen_inc(i, j, k) = (cf_frozen_star(i, j, k) - cf_frozen_inc(i, j, k));
            bulk_cf_inc(i, j, k) = (bulk_cf_star(i, j, k) - bulk_cf_inc(i, j, k));
          } }
        } }
      } }
    }
  }
  }
  return;
}

}  // namespace lfric::physics::cm
