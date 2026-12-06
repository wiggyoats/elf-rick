// increment_rad_cf (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/increment_rad_cf.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/rad_ccf.hpp"

namespace lfric::physics {

// increment_rad_cf (increment_rad_cf.f90 lines 33-326)
void increment_rad_cf(int n_profile, int n_direction, double* azim_factor_p, int n_viewing_level, int* i_rad_layer_p, int i_sph_mode, int i_sph_algorithm, int ms, int ls_trunc, double euler_factor, int isolir, double* mu_0_p, double* kappa_p, double* up_lm_p, int n_red_eigensystem, int n_equation, double* weight_u_p, double* upm_p, double* i_direct_p, double* c_ylm_p, double* flux_direct_p, double* flux_total_p, double* radiance_p, double* j_radiance_p, int nd_profile, int nd_flux_profile, int nd_radiance_profile, int nd_j_profile, int nd_layer, int nd_direction, int nd_viewing_level, int nd_max_order, int nd_sph_equation, int nd_sph_cf_weight, int nd_sph_u_range) {
  using rad_pcf::ip_solar;
  using rad_pcf::ip_sph_direct;
  using rad_pcf::ip_sph_mode_flux;
  using rad_pcf::ip_sph_mode_j;
  using rad_pcf::ip_sph_mode_rad;
  using rad_pcf::ip_sph_reduced_iter;
  using rad_ccf::pi;
  Fa<double, 2> azim_factor(azim_factor_p, 1, nd_profile, 1, nd_direction);
  Fa<int, 1> i_rad_layer(i_rad_layer_p, 1, nd_viewing_level);
  Fa<double, 1> mu_0(mu_0_p, 1, nd_profile);
  Fa<double, 2> kappa(kappa_p, 1, (nd_max_order / 2), 1, (nd_max_order / 2));
  Fa<double, 3> up_lm(up_lm_p, 1, nd_profile, 1, (nd_max_order + 1), 1, nd_direction);
  Fa<double, 4> weight_u(weight_u_p, 1, nd_profile, 1, nd_viewing_level, 1, nd_sph_cf_weight, 1, nd_sph_u_range);
  Fa<double, 2> upm(upm_p, 1, nd_profile, 1, nd_sph_equation);
  Fa<double, 2> i_direct(i_direct_p, 1, nd_profile, 0, nd_layer);
  Fa<double, 3> c_ylm(c_ylm_p, 1, nd_profile, 1, nd_viewing_level, 1, ((ls_trunc + 1) - ms));
  Fa<double, 2> flux_direct(flux_direct_p, 1, nd_flux_profile, 0, nd_layer);
  Fa<double, 2> flux_total(flux_total_p, 1, nd_flux_profile, 1, ((2 * nd_layer) + 2));
  Fa<double, 3> radiance(radiance_p, 1, nd_radiance_profile, 1, nd_viewing_level, 1, nd_direction);
  Fa<double, 2> j_radiance(j_radiance_p, 1, nd_j_profile, 1, nd_viewing_level);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "INCREMENT_RAD_CF";
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int id = uninit_value<int>();
  [[maybe_unused]] int iv = uninit_value<int>();
  [[maybe_unused]] int ie = uninit_value<int>();
  [[maybe_unused]] int ls = uninit_value<int>();
  [[maybe_unused]] int lsr = uninit_value<int>();
  [[maybe_unused]] int offset_u = uninit_value<int>();
  [[maybe_unused]] double contribution = uninit_value<double>();
  [[maybe_unused]] double cnst_ls = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if ((i_sph_algorithm == ip_sph_direct)) {
    { const int _e1 = n_viewing_level;
    for (iv = 1; iv <= _e1; ++iv) {
      offset_u = ((2 * n_red_eigensystem) * ((i_rad_layer(iv) - 1)));
      { const int _e2 = (2 * n_red_eigensystem);
      for (k = 1; k <= _e2; ++k) {
        { const int _e3 = ((ls_trunc + 1) - ms);
        for (lsr = 1; lsr <= _e3; ++lsr) {
          { const int _e4 = n_profile;
          for (l = 1; l <= _e4; ++l) {
            c_ylm(l, iv, lsr) = (c_ylm(l, iv, lsr) + (weight_u(l, iv, lsr, k) * upm(l, (k + offset_u))));
          } }
        } }
      } }
    } }
    if ((i_sph_mode == ip_sph_mode_flux)) {
      { const int _e5 = n_viewing_level;
      for (iv = 1; iv <= _e5; ++iv) {
        { const int _e6 = n_profile;
        for (l = 1; l <= _e6; ++l) {
          contribution = (c_ylm(l, iv, 2) * std::sqrt((pi / 3.0e+00)));
          flux_total(l, ((2 * iv) - 1)) = contribution;
          flux_total(l, (2 * iv)) = (-contribution);
        } }
      } }
      { const int _e7 = ls_trunc; const int _s8 = 2;
      for (ls = 0; _s8 > 0 ? ls <= _e7 : ls >= _e7; ls += _s8) {
        cnst_ls = ((2.0e+00 * kappa(1, (((ls + 2)) / 2))) * std::sqrt((pi / 3.0e+00)));
        { const int _e9 = n_viewing_level;
        for (iv = 1; iv <= _e9; ++iv) {
          { const int _e10 = n_profile;
          for (l = 1; l <= _e10; ++l) {
            contribution = (cnst_ls * c_ylm(l, iv, (ls + 1)));
            flux_total(l, ((2 * iv) - 1)) = (flux_total(l, ((2 * iv) - 1)) - contribution);
            flux_total(l, (2 * iv)) = (flux_total(l, (2 * iv)) - contribution);
          } }
        } }
      } }
      if ((isolir == ip_solar)) {
        { const int _e11 = n_viewing_level;
        for (iv = 1; iv <= _e11; ++iv) {
          { const int _e12 = n_profile;
          for (l = 1; l <= _e12; ++l) {
            flux_direct(l, (iv - 1)) = (i_direct(l, (iv - 1)) * mu_0(l));
            flux_total(l, (2 * iv)) = (flux_total(l, (2 * iv)) + flux_direct(l, (iv - 1)));
          } }
        } }
      }
    } else if ((i_sph_mode == ip_sph_mode_j)) {
      { const int _e13 = n_viewing_level;
      for (iv = 1; iv <= _e13; ++iv) {
        { const int _e14 = n_profile;
        for (l = 1; l <= _e14; ++l) {
          j_radiance(l, iv) = (c_ylm(l, iv, 2) * std::sqrt((4.0e+00 * pi)));
        } }
      } }
      if ((isolir == ip_solar)) {
        { const int _e15 = n_viewing_level;
        for (iv = 1; iv <= _e15; ++iv) {
          { const int _e16 = n_profile;
          for (l = 1; l <= _e16; ++l) {
            j_radiance(l, iv) = (j_radiance(l, iv) + i_direct(l, iv));
          } }
        } }
      }
    } else if ((i_sph_mode == ip_sph_mode_rad)) {
      { const int _e17 = n_direction;
      for (id = 1; id <= _e17; ++id) {
        { const int _e18 = n_viewing_level;
        for (iv = 1; iv <= _e18; ++iv) {
          { const int _e19 = (ls_trunc - ms);
          for (lsr = 1; lsr <= _e19; ++lsr) {
            { const int _e20 = n_profile;
            for (l = 1; l <= _e20; ++l) {
              radiance(l, iv, id) = (radiance(l, iv, id) + ((azim_factor(l, id) * c_ylm(l, iv, lsr)) * up_lm(l, lsr, id)));
            } }
          } }
          { const int _e21 = n_profile;
          for (l = 1; l <= _e21; ++l) {
            radiance(l, iv, id) = (radiance(l, iv, id) + (((euler_factor * azim_factor(l, id)) * c_ylm(l, iv, ((ls_trunc + 1) - ms))) * up_lm(l, ((ls_trunc + 1) - ms), id)));
          } }
        } }
      } }
    }
  } else if ((i_sph_algorithm == ip_sph_reduced_iter)) {
    { const int _e22 = n_direction;
    for (id = 1; id <= _e22; ++id) {
      { const int _e23 = n_viewing_level;
      for (iv = 1; iv <= _e23; ++iv) {
        { const int _e24 = n_equation;
        for (ie = 1; ie <= _e24; ++ie) {
          { const int _e25 = n_profile;
          for (l = 1; l <= _e25; ++l) {
            radiance(l, iv, id) = (radiance(l, iv, id) + ((azim_factor(l, id) * weight_u(l, iv, id, ie)) * upm(l, ie)));
          } }
        } }
      } }
    } }
  }
}

}  // namespace lfric::physics
