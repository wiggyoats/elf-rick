// calc_uplm_sol (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/calc_uplm_sol.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_ccf.hpp"

namespace lfric::physics {

// calc_uplm_sol (calc_uplm_sol.f90 lines 33-158)
void calc_uplm_sol(int n_profile, int ms_min, int ms_max, int* ia_sph_mm_p, int* ls_local_trunc_p, double* zen_0_p, double* uplm_sol_p, int nd_profile, int nd_max_order, int nd_sph_coeff) {
  using rad_ccf::pi;
  Fa<int, 1> ia_sph_mm(ia_sph_mm_p, 0, nd_max_order);
  Fa<int, 1> ls_local_trunc(ls_local_trunc_p, 0, nd_max_order);
  Fa<double, 1> zen_0(zen_0_p, 1, nd_profile);
  Fa<double, 2> uplm_sol(uplm_sol_p, 1, nd_profile, 1, nd_sph_coeff);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "CALC_UPLM_SOL";
  [[maybe_unused]] int ls = uninit_value<int>();
  [[maybe_unused]] int ms = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] double product = uninit_value<double>();
  [[maybe_unused]] double lsr = uninit_value<double>();
  [[maybe_unused]] double msr = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = ms_max;
  for (ms = ms_min; ms <= _e1; ++ms) {
    j = ia_sph_mm(ms);
    product = 1.0e+00;
    msr = static_cast<double>(ms);
    if ((ms > 0)) {
      { const int _e2 = ms;
      for (k = 1; k <= _e2; ++k) {
        product = (((1.0e+00 - (5.0e-01 / static_cast<double>(k)))) * product);
      } }
      { const int _e3 = n_profile;
      for (l = 1; l <= _e3; ++l) {
        uplm_sol(l, j) = (fipow(((-1.0e+00)), ms) * std::sqrt((((fipow(((1.0e+00 - (zen_0(l) * zen_0(l)))), ms) * product) * (((2.0e+00 * msr) + 1.0e+00))) / ((4.0e+00 * pi)))));
      } }
    } else {
      { const int _e4 = n_profile;
      for (l = 1; l <= _e4; ++l) {
        uplm_sol(l, j) = (1.0e+00 / std::sqrt((4.0e+00 * pi)));
      } }
    }
    if ((ms <= (ls_local_trunc(ms) + 1))) {
      { const int _e5 = n_profile;
      for (l = 1; l <= _e5; ++l) {
        uplm_sol(l, (j + 1)) = (-((zen_0(l) * std::sqrt(((2.0e+00 * msr) + 3.0e+00))) * uplm_sol(l, j)));
      } }
    }
    { const int _e6 = (ls_local_trunc(ms) + 1);
    for (ls = (ms + 2); ls <= _e6; ++ls) {
      j = ((ia_sph_mm(ms) + ls) - ms);
      lsr = static_cast<double>(ls);
      { const int _e7 = n_profile;
      for (l = 1; l <= _e7; ++l) {
        uplm_sol(l, j) = (((std::sqrt(((((((2.0e+00 * lsr) - 1.0e+00)) * (((2.0e+00 * lsr) + 1.0e+00)))) / ((((lsr + msr)) * ((lsr - msr)))))) * ((-zen_0(l)))) * uplm_sol(l, (j - 1))) - (std::sqrt((((((((2.0e+00 * lsr) + 1.0e+00)) * (((lsr - 1.0e+00) - msr))) * (((lsr - 1.0e+00) + msr)))) / ((((((2.0e+00 * lsr) - 3.0e+00)) * ((lsr - msr))) * ((lsr + msr)))))) * uplm_sol(l, (j - 2))));
      } }
    } }
  } }
}

}  // namespace lfric::physics
