// calc_brdf (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/calc_brdf.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/rad_ccf.hpp"
#include "physics/socrates/eval_uplm.hpp"

namespace lfric::physics {

// calc_brdf (calc_brdf.f90 lines 48-303)
void calc_brdf(int isolir, int ms_min, int ms_max, int* ia_sph_mm_p, double* uplm_sol_p, double* uplm_zero_p, int n_brdf_basis_fnc, int ls_brdf_trunc, double* f_brdf_p, int n_profile, int n_direction, double* direction_p, double* brdf_sol_p, double* brdf_hemi_p, int nd_profile, int nd_radiance_profile, int nd_direction, int nd_max_order, int nd_sph_coeff, int nd_brdf_basis_fnc, int nd_brdf_trunc) {
  using rad_pcf::ip_solar;
  using rad_pcf::ip_infra_red;
  using rad_ccf::pi;
  Fa<int, 1> ia_sph_mm(ia_sph_mm_p, 0, nd_max_order);
  Fa<double, 2> uplm_sol(uplm_sol_p, 1, nd_profile, 1, nd_sph_coeff);
  Fa<double, 1> uplm_zero(uplm_zero_p, 1, nd_sph_coeff);
  Fa<double, 4> f_brdf(f_brdf_p, 1, nd_brdf_basis_fnc, 0, (nd_brdf_trunc / 2), 0, (nd_brdf_trunc / 2), 0, nd_brdf_trunc);
  Fa<double, 3> direction(direction_p, 1, nd_radiance_profile, 1, nd_direction, 1, 2);
  Fa<double, 3> brdf_sol(brdf_sol_p, 1, nd_profile, 1, nd_brdf_basis_fnc, 1, nd_direction);
  Fa<double, 3> brdf_hemi(brdf_hemi_p, 1, nd_profile, 1, nd_brdf_basis_fnc, 1, nd_direction);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "CALC_BRDF";
  [[maybe_unused]] int ls = uninit_value<int>();
  [[maybe_unused]] int lsr = uninit_value<int>();
  [[maybe_unused]] int ls_p = uninit_value<int>();
  [[maybe_unused]] int lsr_p = uninit_value<int>();
  [[maybe_unused]] int ms = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int id = uninit_value<int>();
  [[maybe_unused]] Fal<double, 3> up_lm; up_lm.allocate(1, nd_profile, 1, (nd_brdf_trunc + 1), 1, nd_direction);
  [[maybe_unused]] Fal<double, 2> ss1; ss1.allocate(1, nd_profile, 0, nd_brdf_trunc);
  [[maybe_unused]] Fal<double, 2> azim_factor; azim_factor.allocate(1, nd_profile, 1, nd_direction);
  [[maybe_unused]] Fal<double, 1> kappa; kappa.allocate(1, (nd_brdf_trunc + 1));
  [[maybe_unused]] Fal<double, 1> fk; fk.allocate(1, (nd_brdf_trunc + 1));
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if ((isolir == ip_solar)) {
    { const int _e1 = n_direction;
    for (id = 1; id <= _e1; ++id) {
      { const int _e2 = n_brdf_basis_fnc;
      for (j = 1; j <= _e2; ++j) {
        { const int _e3 = n_profile;
        for (l = 1; l <= _e3; ++l) {
          brdf_sol(l, j, id) = 0.0e+00;
        } }
      } }
    } }
    { const int _e4 = std::min<int>(ms_max, ls_brdf_trunc);
    for (ms = ms_min; ms <= _e4; ++ms) {
      if ((ms == 0)) {
        { const int _e5 = n_direction;
        for (id = 1; id <= _e5; ++id) {
          { const int _e6 = n_profile;
          for (l = 1; l <= _e6; ++l) {
            azim_factor(l, id) = 1.0e+00;
          } }
        } }
      } else {
        { const int _e7 = n_direction;
        for (id = 1; id <= _e7; ++id) {
          { const int _e8 = n_profile;
          for (l = 1; l <= _e8; ++l) {
            azim_factor(l, id) = (2.0e+00 * std::cos((static_cast<double>(ms) * direction(l, id, 2))));
          } }
        } }
      }
      { const int _e9 = n_direction;
      for (id = 1; id <= _e9; ++id) {
        eval_uplm(ms, ls_brdf_trunc, n_profile, &direction(1, id, 1), &up_lm(1, 1, id), nd_profile);
      } }
      { const int _e10 = n_brdf_basis_fnc;
      for (j = 1; j <= _e10; ++j) {
        { const int _e11 = ls_brdf_trunc; const int _s12 = 2;
        for (ls = ms; _s12 > 0 ? ls <= _e11 : ls >= _e11; ls += _s12) {
          { const int _e13 = n_profile;
          for (l = 1; l <= _e13; ++l) {
            ss1(l, ls) = (f_brdf(j, (ls / 2), (ms / 2), ms) * uplm_sol(l, ia_sph_mm(ms)));
          } }
          { const int _e14 = ls_brdf_trunc; const int _s15 = 2;
          for (ls_p = (ms + 2); _s15 > 0 ? ls_p <= _e14 : ls_p >= _e14; ls_p += _s15) {
            { const int _e16 = n_profile;
            for (l = 1; l <= _e16; ++l) {
              ss1(l, ls) = (f_brdf(j, (ls / 2), (ls_p / 2), ms) * uplm_sol(l, ((ia_sph_mm(ms) + ls_p) - ms)));
            } }
          } }
        } }
        { const int _e17 = n_direction;
        for (id = 1; id <= _e17; ++id) {
          { const int _e18 = ls_brdf_trunc; const int _s19 = 2;
          for (ls = ms; _s19 > 0 ? ls <= _e18 : ls >= _e18; ls += _s19) {
            { const int _e20 = n_profile;
            for (l = 1; l <= _e20; ++l) {
              brdf_sol(l, j, id) = (brdf_sol(l, j, id) + ((ss1(l, ls) * up_lm(l, ((ls + 1) - ms), id)) * azim_factor(l, id)));
            } }
          } }
        } }
      } }
    } }
  } else if ((isolir == ip_infra_red)) {
    { const int _e21 = n_direction;
    for (id = 1; id <= _e21; ++id) {
      { const int _e22 = n_brdf_basis_fnc;
      for (j = 1; j <= _e22; ++j) {
        { const int _e23 = n_profile;
        for (l = 1; l <= _e23; ++l) {
          brdf_hemi(l, j, id) = 0.0e+00;
        } }
      } }
    } }
    { const int _e24 = 0;
    for (ms = ms_min; ms <= _e24; ++ms) {
      { const int _e25 = ((ls_brdf_trunc - ms) + 1); const int _s26 = 2;
      for (lsr_p = 1; _s26 > 0 ? lsr_p <= _e25 : lsr_p >= _e25; lsr_p += _s26) {
        kappa(lsr_p) = ((((2.0e+00 * pi) * uplm_zero(((ia_sph_mm(0) + lsr_p) - 1))) * uplm_zero(2)) / static_cast<double>((((lsr_p - 2)) * (((lsr + 1) + (2 * ms))))));
      } }
      { const int _e27 = n_direction;
      for (id = 1; id <= _e27; ++id) {
        eval_uplm(ms, ls_brdf_trunc, n_profile, &direction(1, id, 1), &up_lm(1, 1, id), nd_profile);
      } }
      { const int _e28 = n_brdf_basis_fnc;
      for (j = 1; j <= _e28; ++j) {
        { const int _e29 = ((ls_brdf_trunc - ms) + 1); const int _s30 = 2;
        for (lsr = 1; _s30 > 0 ? lsr <= _e29 : lsr >= _e29; lsr += _s30) {
          fk(lsr) = 0.0e+00;
          { const int _e31 = ((ls_brdf_trunc - ms) + 1); const int _s32 = 2;
          for (lsr_p = 1; _s32 > 0 ? lsr_p <= _e31 : lsr_p >= _e31; lsr_p += _s32) {
            fk(lsr) = (fk(lsr) + (kappa(lsr_p) * f_brdf(j, ((((lsr - 1) + ms)) / 2), ((((lsr_p - 1) + ms)) / 2), ms)));
          } }
          { const int _e33 = n_direction;
          for (id = 1; id <= _e33; ++id) {
            { const int _e34 = n_profile;
            for (l = 1; l <= _e34; ++l) {
              brdf_hemi(l, j, id) = (brdf_hemi(l, j, id) + (fk(lsr) * up_lm(l, lsr, id)));
            } }
          } }
        } }
      } }
    } }
  }
}

}  // namespace lfric::physics
