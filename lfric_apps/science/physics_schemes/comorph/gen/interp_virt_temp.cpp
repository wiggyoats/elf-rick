// interp_virt_temp (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/interp_virt_temp.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"

namespace lfric::physics::cm {

// interp_virt_temp (interp_virt_temp.f90 lines 33-160)
void interp_virt_temp(int* lb_hf_p, int* ub_hf_p, double* height_full_p, int* lb_hh_p, int* ub_hh_p, double* height_half_p, int* lb_pf_p, int* ub_pf_p, double* pressure_full_p, int* lb_ph_p, int* ub_ph_p, double* pressure_half_p, double* virt_temp_full_p, double* virt_temp_half_p) {
  using comorph_constants_mod::nx_full;
  using comorph_constants_mod::ny_full;
  using comorph_constants_mod::k_bot_conv;
  using comorph_constants_mod::k_top_conv;
  using comorph_constants_mod::r_dry;
  using comorph_constants_mod::cp_dry;
  V1<int> lb_hf{lb_hf_p, 1};
  V1<int> ub_hf{ub_hf_p, 1};
  V3<double> height_full{height_full_p, lb_hf(1), (ub_hf(1)) - (lb_hf(1)) + 1, lb_hf(2), (ub_hf(2)) - (lb_hf(2)) + 1, lb_hf(3), (ub_hf(3)) - (lb_hf(3)) + 1};
  V1<int> lb_hh{lb_hh_p, 1};
  V1<int> ub_hh{ub_hh_p, 1};
  V3<double> height_half{height_half_p, lb_hh(1), (ub_hh(1)) - (lb_hh(1)) + 1, lb_hh(2), (ub_hh(2)) - (lb_hh(2)) + 1, lb_hh(3), (ub_hh(3)) - (lb_hh(3)) + 1};
  V1<int> lb_pf{lb_pf_p, 1};
  V1<int> ub_pf{ub_pf_p, 1};
  V3<double> pressure_full{pressure_full_p, lb_pf(1), (ub_pf(1)) - (lb_pf(1)) + 1, lb_pf(2), (ub_pf(2)) - (lb_pf(2)) + 1, lb_pf(3), (ub_pf(3)) - (lb_pf(3)) + 1};
  V1<int> lb_ph{lb_ph_p, 1};
  V1<int> ub_ph{ub_ph_p, 1};
  V3<double> pressure_half{pressure_half_p, lb_ph(1), (ub_ph(1)) - (lb_ph(1)) + 1, lb_ph(2), (ub_ph(2)) - (lb_ph(2)) + 1, lb_ph(3), (ub_ph(3)) - (lb_ph(3)) + 1};
  V3<double> virt_temp_full{virt_temp_full_p, 1, (nx_full), 1, (ny_full), k_bot_conv, (k_top_conv) - (k_bot_conv) + 1};
  V3<double> virt_temp_half{virt_temp_half_p, 1, (nx_full), 1, (ny_full), k_bot_conv, ((k_top_conv + 1)) - (k_bot_conv) + 1};
  [[maybe_unused]] A3<double> theta_v_full(1, nx_full, 1, ny_full, k_bot_conv, k_top_conv);
  [[maybe_unused]] double dtvdz = uninit_value<double>();
  [[maybe_unused]] double rd_over_cpd = uninit_value<double>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  rd_over_cpd = static_cast<double>((r_dry / cp_dry));
  { const int _e1 = k_top_conv;
  for (k = k_bot_conv; k <= _e1; ++k) {
    { const int _e2 = ny_full;
    for (j = 1; j <= _e2; ++j) {
      { const int _e3 = nx_full;
      for (i = 1; i <= _e3; ++i) {
        theta_v_full(i, j, k) = (virt_temp_full(i, j, k) * (frpow(pressure_full(i, j, k), ((-rd_over_cpd)))));
      } }
    } }
  } }
  { const int _e4 = ny_full;
  for (j = 1; j <= _e4; ++j) {
    { const int _e5 = nx_full;
    for (i = 1; i <= _e5; ++i) {
      virt_temp_half(i, j, k_bot_conv) = theta_v_full(i, j, k_bot_conv);
      virt_temp_half(i, j, (k_top_conv + 1)) = theta_v_full(i, j, k_top_conv);
    } }
  } }
  { const int _e6 = k_top_conv;
  for (k = (k_bot_conv + 1); k <= _e6; ++k) {
    { const int _e7 = ny_full;
    for (j = 1; j <= _e7; ++j) {
      { const int _e8 = nx_full;
      for (i = 1; i <= _e8; ++i) {
        dtvdz = (((theta_v_full(i, j, k) - theta_v_full(i, j, (k - 1)))) / ((height_full(i, j, k) - height_full(i, j, (k - 1)))));
        virt_temp_half(i, j, k) = (theta_v_full(i, j, (k - 1)) + (((height_half(i, j, k) - height_full(i, j, (k - 1)))) * dtvdz));
      } }
    } }
  } }
  { const int _e9 = (k_top_conv + 1);
  for (k = k_bot_conv; k <= _e9; ++k) {
    { const int _e10 = ny_full;
    for (j = 1; j <= _e10; ++j) {
      { const int _e11 = nx_full;
      for (i = 1; i <= _e11; ++i) {
        virt_temp_half(i, j, k) = (virt_temp_half(i, j, k) * (frpow(pressure_half(i, j, k), (rd_over_cpd))));
      } }
    } }
  } }
  return;
}

}  // namespace lfric::physics::cm
