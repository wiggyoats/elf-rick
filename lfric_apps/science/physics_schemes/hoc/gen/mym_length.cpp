// mym_length (HoC boundary layer and Smith cloud), ported from the preprocessed Fortran by hoc/f2c/f2c.py
#include "science/physics_schemes/hoc/gen/mym_length.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/hoc/modules/mym_const_mod.hpp"
#include "science/physics_schemes/hoc/modules/mym_option_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/turb_diff_mod.hpp"

namespace lfric::physics::hoc {

// mym_length (mym_length.f90 lines 56-238)
void mym_length(int row_length, int rows, int halo_i, int halo_j, int bl_levels, double* qke_p, double* z_uv_p, double* z_tq_p, double* dbdz_p, double* delta_smag_p, double* r_mosurf_p, double* fb_surf_p, double* qkw_p, double* el_p) {
  using mym_const_mod::my_alpha4;
  using mym_const_mod::one_third;
  using mym_const_mod::elt_min;
  using mym_const_mod::my_alpha1;
  using mym_const_mod::my_alpha2;
  using mym_const_mod::my_alpha3;
  using mym_option_mod::tke_levels;
  using mym_option_mod::my_z_limit_elb;
  using mym_option_mod::l_3dtke;
  using mym_option_mod::l_use_l_sq;
  using planet_constants_mod::vkman;
  using turb_diff_mod::mix_factor;
  V3<double> qke{qke_p, (1 - halo_i), ((row_length + halo_i)) - ((1 - halo_i)) + 1, (1 - halo_j), ((rows + halo_j)) - ((1 - halo_j)) + 1, 1, (bl_levels)};
  V3<double> z_uv{z_uv_p, 1, (row_length), 1, (rows), 1, ((bl_levels + 1))};
  V3<double> z_tq{z_tq_p, 1, (row_length), 1, (rows), 1, (bl_levels)};
  V3<double> dbdz{dbdz_p, 1, (row_length), 1, (rows), 2, (tke_levels) - (2) + 1};
  V2<double> delta_smag{delta_smag_p, 1, (row_length), 1, (rows)};
  V2<double> r_mosurf{r_mosurf_p, 1, (row_length), 1, (rows)};
  V2<double> fb_surf{fb_surf_p, 1, (row_length), 1, (rows)};
  V3<double> qkw{qkw_p, 1, (row_length), 1, (rows), 1, (tke_levels)};
  V3<double> el{el_p, 1, (row_length), 1, (rows), 1, (tke_levels)};
  const double zmax = 1.0;
  const double cns = 2.7;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "MYM_LENGTH";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] double qdz = uninit_value<double>();
  [[maybe_unused]] double alp32 = uninit_value<double>();
  [[maybe_unused]] double rbv = uninit_value<double>();
  [[maybe_unused]] double elb = uninit_value<double>();
  [[maybe_unused]] double els = uninit_value<double>();
  [[maybe_unused]] double ell = uninit_value<double>();
  [[maybe_unused]] double ellt = uninit_value<double>();
  [[maybe_unused]] double zeta = uninit_value<double>();
  [[maybe_unused]] A2<double> elt(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> vsc(1, row_length, 1, rows);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = rows;
  for (j = 1; j <= _e1; ++j) {
    { const int _e2 = row_length;
    for (i = 1; i <= _e2; ++i) {
      elt(i, j) = 0.0;
      vsc(i, j) = 0.0;
    } }
  } }
  { const int _e3 = tke_levels;
  for (k = 1; k <= _e3; ++k) {
    { const int _e4 = rows;
    for (j = 1; j <= _e4; ++j) {
      { const int _e5 = row_length;
      for (i = 1; i <= _e5; ++i) {
        qkw(i, j, k) = std::sqrt(fmax2(qke(i, j, k), 1.0e-20));
      } }
    } }
  } }
  { const int _e6 = tke_levels;
  for (k = 2; k <= _e6; ++k) {
    { const int _e7 = rows;
    for (j = 1; j <= _e7; ++j) {
      { const int _e8 = row_length;
      for (i = 1; i <= _e8; ++i) {
        qdz = (qkw(i, j, k) * ((z_uv(i, j, k) - z_uv(i, j, (k - 1)))));
        elt(i, j) = (elt(i, j) + (qdz * z_tq(i, j, (k - 1))));
        vsc(i, j) = (vsc(i, j) + qdz);
      } }
    } }
  } }
  { const int _e9 = rows;
  for (j = 1; j <= _e9; ++j) {
    { const int _e10 = row_length;
    for (i = 1; i <= _e10; ++i) {
      elt(i, j) = fmax2(((my_alpha1 * elt(i, j)) / ((vsc(i, j) + 1.0e-10))), elt_min);
      vsc(i, j) = frpow(((elt(i, j) * fmax2(fb_surf(i, j), 0.0))), one_third);
    } }
  } }
  alp32 = (my_alpha3 / my_alpha2);
  { const int _e11 = tke_levels;
  for (k = 2; k <= _e11; ++k) {
    { const int _e12 = rows;
    for (j = 1; j <= _e12; ++j) {
      { const int _e13 = row_length;
      for (i = 1; i <= _e13; ++i) {
        if ((dbdz(i, j, k) > 0.0)) {
          rbv = (1.0 / std::sqrt(dbdz(i, j, k)));
          elb = (((my_alpha2 * qkw(i, j, k)) * rbv) * ((1.0 + (alp32 * std::sqrt(((vsc(i, j) * rbv) / elt(i, j)))))));
        } else {
          elb = 1.0e10;
        }
        if ((z_tq(i, j, (k - 1)) > my_z_limit_elb)) {
          elb = fmin2(elb, (z_uv(i, j, k) - z_uv(i, j, (k - 1))));
        }
        zeta = (z_tq(i, j, (k - 1)) * r_mosurf(i, j));
        if ((zeta > 0.0)) {
          els = ((vkman * z_tq(i, j, (k - 1))) / ((1.0 + (cns * fmin2(zeta, zmax)))));
        } else {
          els = ((vkman * z_tq(i, j, (k - 1))) * fmin2(frpow(((1.0 - (my_alpha4 * zeta))), 0.2), 2.0));
        }
        if (l_3dtke) {
          ell = (mix_factor * delta_smag(i, j));
          if (l_use_l_sq) {
            ellt = (elb / ((((elb / elt(i, j)) + (elb / els)) + 1.0)));
            el(i, j, k) = std::sqrt((1.0 / (((1.0 / ((ellt * ellt))) + (1.0 / ((ell * ell)))))));
          } else {
            el(i, j, k) = (elb / (((((elb / elt(i, j)) + (elb / els)) + (elb / ell)) + 1.0)));
          }
        } else {
          el(i, j, k) = (elb / ((((elb / elt(i, j)) + (elb / els)) + 1.0)));
        }
      } }
    } }
  } }
  { const int _e14 = rows;
  for (j = 1; j <= _e14; ++j) {
    { const int _e15 = row_length;
    for (i = 1; i <= _e15; ++i) {
      el(i, j, 1) = el(i, j, 2);
    } }
  } }
  return;
}

}  // namespace lfric::physics::hoc
