// calc_uplm_zero (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/calc_uplm_zero.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_ccf.hpp"

namespace lfric::physics {

// calc_uplm_zero (calc_uplm_zero.f90 lines 34-127)
void calc_uplm_zero(int ms_min, int ms_max, int* ia_sph_mm_p, int* ls_local_trunc_p, double* uplm_zero_p, int nd_max_order, int nd_sph_coeff) {
  using rad_ccf::pi;
  Fa<int, 1> ia_sph_mm(ia_sph_mm_p, 0, nd_max_order);
  Fa<int, 1> ls_local_trunc(ls_local_trunc_p, 0, nd_max_order);
  Fa<double, 1> uplm_zero(uplm_zero_p, 1, nd_sph_coeff);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "CALC_UPLM_ZERO";
  [[maybe_unused]] int ls = uninit_value<int>();
  [[maybe_unused]] int ms = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = ms_max;
  for (ms = ms_min; ms <= _e1; ++ms) {
    j = ia_sph_mm(ms);
    uplm_zero(j) = (1.0e+00 / ((4.0e+00 * pi)));
    { const int _e2 = ((2 * ms) + 1); const int _s3 = 2;
    for (k = 3; _s3 > 0 ? k <= _e2 : k >= _e2; k += _s3) {
      uplm_zero(j) = ((uplm_zero(j) * static_cast<double>(k)) / static_cast<double>((k - 1)));
    } }
    uplm_zero(j) = (static_cast<double>((1 - (2 * (ms % 2)))) * std::sqrt(uplm_zero(j)));
    j = (j + 1);
    uplm_zero(j) = (3.0e+00 / ((4.0e+00 * pi)));
    { const int _e4 = ((2 * ms) + 3); const int _s5 = 2;
    for (k = 5; _s5 > 0 ? k <= _e4 : k >= _e4; k += _s5) {
      uplm_zero(j) = ((uplm_zero(j) * static_cast<double>(k)) / static_cast<double>((k - 3)));
    } }
    uplm_zero(j) = (static_cast<double>((1 - (2 * (ms % 2)))) * std::sqrt(uplm_zero(j)));
    { const int _e6 = (ls_local_trunc(ms) - 1); const int _s7 = 2;
    for (ls = (ms + 2); _s7 > 0 ? ls <= _e6 : ls >= _e6; ls += _s7) {
      j = ((ia_sph_mm(ms) + ls) - ms);
      uplm_zero(j) = (-(uplm_zero((j - 2)) * std::sqrt((static_cast<double>((((((2 * ls) + 1)) * (((ls + ms) - 1))) * (((ls - ms) - 1)))) / static_cast<double>((((((2 * ls) - 3)) * ((ls + ms))) * ((ls - ms))))))));
      uplm_zero((j + 1)) = (-(uplm_zero((j - 1)) * std::sqrt((static_cast<double>((((((2 * ls) + 3)) * (((ls + 1) + ms))) * (((ls + 1) - ms)))) / static_cast<double>((((((2 * ls) - 1)) * ((ls + ms))) * ((ls - ms))))))));
    } }
  } }
}

}  // namespace lfric::physics
