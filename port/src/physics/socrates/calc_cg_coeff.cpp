// calc_cg_coeff (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/calc_cg_coeff.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

// calc_cg_coeff (calc_cg_coeff.f90 lines 36-98)
void calc_cg_coeff(int ls_max_order, int* ia_sph_mm_p, int ms_min, int* ms_trunc_p, double* cg_coeff_p, int nd_max_order, int nd_sph_coeff) {
  Fa<int, 1> ia_sph_mm(ia_sph_mm_p, 0, nd_max_order);
  Fa<int, 1> ms_trunc(ms_trunc_p, 0, nd_max_order);
  Fa<double, 1> cg_coeff(cg_coeff_p, 1, nd_sph_coeff);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "CALC_CG_COEFF";
  [[maybe_unused]] int ls = uninit_value<int>();
  [[maybe_unused]] int ms = uninit_value<int>();
  [[maybe_unused]] double inv = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = ls_max_order;
  for (ls = 0; ls <= _e1; ++ls) {
    inv = (1.0e+00 / static_cast<double>(((((2 * ls) + 1)) * (((2 * ls) + 3)))));
    { const int _e2 = ms_trunc(ls);
    for (ms = ms_min; ms <= _e2; ++ms) {
      cg_coeff(((ia_sph_mm(ms) + ls) - ms)) = std::sqrt((static_cast<double>(((((ls + 1) - ms)) * (((ls + 1) + ms)))) * inv));
    } }
  } }
}

}  // namespace lfric::physics
