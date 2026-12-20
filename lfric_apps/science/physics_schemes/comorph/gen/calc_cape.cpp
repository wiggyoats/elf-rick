// calc_cape (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/calc_cape.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_2d_mod.hpp"
#include "science/physics_schemes/comorph/modules/sublevs_mod.hpp"

namespace lfric::physics::cm {

// calc_cape (calc_cape.f90 lines 31-267)
void calc_cape(int n_points, float* sublevs_p, int* i_next_p, lg* l_within_bl_p, int* index_ij_p, int ij_first, int ij_last, float* fields_2d_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::one;
  using comorph_constants_mod::half;
  using comorph_constants_mod::gravity;
  using comorph_constants_mod::l_calc_cape;
  using comorph_constants_mod::l_calc_mfw_cape;
  using fields_2d_mod::n_fields_2d;
  using fields_2d_mod::i_mfw_cape;
  using fields_2d_mod::i_int_m_dz;
  using fields_2d_mod::i_m_ref;
  using sublevs_mod::max_sublevs;
  using sublevs_mod::n_sublev_vars;
  using sublevs_mod::i_prev;
  using sublevs_mod::j_height;
  using sublevs_mod::j_mean_buoy;
  using sublevs_mod::j_massflux_d;
  using sublevs_mod::j_env_tv;
  V3<float> sublevs{sublevs_p, 1, (n_points), 1, (n_sublev_vars), 1, (max_sublevs)};
  V1<int> i_next{i_next_p, 1};
  V1<lg> l_within_bl{l_within_bl_p, 1};
  V1<int> index_ij{index_ij_p, 1};
  V2<float> fields_2d{fields_2d_p, ij_first, (ij_last) - (ij_first) + 1, 1, (n_fields_2d)};
  [[maybe_unused]] float dz = uninit_value<float>();
  [[maybe_unused]] A1<float> b_dz(1, n_points);
  [[maybe_unused]] A1<float> mb_dz(1, n_points);
  [[maybe_unused]] A1<float> m_dz(1, n_points);
  [[maybe_unused]] A1<float> mm_dz(1, n_points);
  [[maybe_unused]] float dbuoy_lev = uninit_value<float>();
  [[maybe_unused]] float dbuoy_next = uninit_value<float>();
  [[maybe_unused]] float interp = uninit_value<float>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i_lev = uninit_value<int>();
  [[maybe_unused]] int ij = uninit_value<int>();
  if ((![&]() { for (int _i1 = 1; _i1 <= n_points; ++_i1) if (!(l_within_bl(_i1))) return false; return true; }())) {
    if (l_calc_cape) {
      throw std::runtime_error("calc_cape: lines 103-117 not ported (not run in the BOMEX reference)");
    }
    if (l_calc_mfw_cape) {
      { const int _e2 = n_points;
      for (ic = 1; ic <= _e2; ++ic) {
        dz = (sublevs(ic, j_height, (i_prev + 1)) - sublevs(ic, j_height, i_prev));
        mb_dz(ic) = (((gravity * half) * dz) * ((((sublevs(ic, j_massflux_d, i_prev) * sublevs(ic, j_mean_buoy, i_prev)) / sublevs(ic, j_env_tv, i_prev)) + ((sublevs(ic, j_massflux_d, (i_prev + 1)) * sublevs(ic, j_mean_buoy, (i_prev + 1))) / sublevs(ic, j_env_tv, (i_prev + 1))))));
        m_dz(ic) = ((half * dz) * ((sublevs(ic, j_massflux_d, i_prev) + sublevs(ic, j_massflux_d, (i_prev + 1)))));
        mm_dz(ic) = ((half * dz) * ((fipow(sublevs(ic, j_massflux_d, i_prev), 2) + fipow(sublevs(ic, j_massflux_d, (i_prev + 1)), 2))));
      } }
    }
    { const int _e3 = n_points;
    for (ic = 1; ic <= _e3; ++ic) {
      if (((i_next(ic) > (i_prev + 1)) && ((!l_within_bl(ic))))) {
        dbuoy_next = (sublevs(ic, j_mean_buoy, i_next(ic)) - sublevs(ic, j_mean_buoy, i_prev));
        { const int _e4 = (i_next(ic) - 1);
        for (i_lev = (i_prev + 1); i_lev <= _e4; ++i_lev) {
          dbuoy_lev = (sublevs(ic, j_mean_buoy, i_lev) - sublevs(ic, j_mean_buoy, i_prev));
          if ((dbuoy_lev > zero)) {
            if ((dbuoy_lev < dbuoy_next)) {
              interp = (dbuoy_lev / dbuoy_next);
            } else {
              interp = one;
            }
          } else if ((dbuoy_lev < zero)) {
            if ((dbuoy_lev > dbuoy_next)) {
              interp = (dbuoy_lev / dbuoy_next);
            } else {
              interp = one;
            }
          } else {
            interp = zero;
          }
          sublevs(ic, j_massflux_d, i_lev) = ((((one - interp)) * sublevs(ic, j_massflux_d, i_prev)) + (interp * sublevs(ic, j_massflux_d, i_next(ic))));
        } }
        if (l_calc_cape) {
          throw std::runtime_error("calc_cape: lines 193-202 not ported (not run in the BOMEX reference)");
        }
        if (l_calc_mfw_cape) {
          mb_dz(ic) = zero;
          m_dz(ic) = zero;
          mm_dz(ic) = zero;
          { const int _e5 = i_next(ic);
          for (i_lev = i_prev; i_lev <= _e5; ++i_lev) {
            dz = (half * ((sublevs(ic, j_height, std::min<int>((i_lev + 1), i_next(ic))) - sublevs(ic, j_height, std::max<int>((i_lev - 1), i_prev)))));
            mb_dz(ic) = (mb_dz(ic) + ((((gravity * dz) * sublevs(ic, j_massflux_d, i_lev)) * sublevs(ic, j_mean_buoy, i_lev)) / sublevs(ic, j_env_tv, i_lev)));
            m_dz(ic) = (m_dz(ic) + (dz * sublevs(ic, j_massflux_d, i_lev)));
            mm_dz(ic) = (mm_dz(ic) + (dz * fipow(sublevs(ic, j_massflux_d, i_lev), 2)));
          } }
        }
      }
    } }
    if (l_calc_cape) {
      throw std::runtime_error("calc_cape: lines 238-243 not ported (not run in the BOMEX reference)");
    }
    if (l_calc_mfw_cape) {
      { const int _e6 = n_points;
      for (ic = 1; ic <= _e6; ++ic) {
        if ((!l_within_bl(ic))) {
          ij = index_ij(ic);
          fields_2d(ij, i_mfw_cape) = (fields_2d(ij, i_mfw_cape) + mb_dz(ic));
          fields_2d(ij, i_int_m_dz) = (fields_2d(ij, i_int_m_dz) + std::abs(m_dz(ic)));
          fields_2d(ij, i_m_ref) = (fields_2d(ij, i_m_ref) + std::abs(mm_dz(ic)));
        }
      } }
    }
  }
  return;
}

}  // namespace lfric::physics::cm
