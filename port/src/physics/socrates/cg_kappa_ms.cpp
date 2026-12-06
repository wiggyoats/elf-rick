// cg_kappa_ms (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/cg_kappa_ms.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

// cg_kappa_ms (cg_kappa_ms.f90 lines 39-130)
void cg_kappa_ms(int ms, int ls_trunc, int ls_brdf_trunc, double* cg_coeff_p, double* kappa_p, double* cgk_p, int nd_max_order, int nd_brdf_trunc) {
  Fa<double, 1> cg_coeff(cg_coeff_p, 1, ((ls_trunc - ms) + 1));
  Fa<double, 2> kappa(kappa_p, 1, (nd_max_order / 2), 1, (nd_max_order / 2));
  Fa<double, 2> cgk(cgk_p, 1, ((nd_brdf_trunc / 2) + 1), 1, nd_max_order);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "CG_KAPPA_MS";
  [[maybe_unused]] int lsr_p = uninit_value<int>();
  [[maybe_unused]] int lsr = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = ((ls_trunc + 1) - ms); const int _s2 = 2;
  for (lsr = 1; _s2 > 0 ? lsr <= _e1 : lsr >= _e1; lsr += _s2) {
    cgk(1, lsr) = (cg_coeff(1) * kappa(1, (((lsr + 1)) / 2)));
    { const int _e3 = (((ls_brdf_trunc - ms) + 1) - (ms % 2)); const int _s4 = 2;
    for (lsr_p = 3; _s4 > 0 ? lsr_p <= _e3 : lsr_p >= _e3; lsr_p += _s4) {
      cgk((((lsr_p + 1)) / 2), lsr) = ((cg_coeff(lsr_p) * kappa((((lsr_p + 1)) / 2), (((lsr + 1)) / 2))) + (cg_coeff((lsr_p - 1)) * kappa((((lsr_p - 1)) / 2), (((lsr + 1)) / 2))));
    } }
  } }
  { const int _e5 = ((ls_trunc + 1) - ms); const int _s6 = 2;
  for (lsr = 2; _s6 > 0 ? lsr <= _e5 : lsr >= _e5; lsr += _s6) {
    { const int _e7 = (((ls_brdf_trunc - ms) + 1) - (ms % 2)); const int _s8 = 2;
    for (lsr_p = 1; _s8 > 0 ? lsr_p <= _e7 : lsr_p >= _e7; lsr_p += _s8) {
      cgk((((lsr_p + 1)) / 2), lsr) = 0.0e+00;
    } }
  } }
  { const int _e9 = (((ls_brdf_trunc - ms) - (ms % 2)) + 2); const int _s10 = 2;
  for (lsr = 2; _s10 > 0 ? lsr <= _e9 : lsr >= _e9; lsr += _s10) {
    cgk((lsr / 2), lsr) = (cg_coeff((lsr - 1)) * 0.5e+00);
  } }
  { const int _e11 = ((ls_brdf_trunc - ms) - (ms % 2)); const int _s12 = 2;
  for (lsr = 2; _s12 > 0 ? lsr <= _e11 : lsr >= _e11; lsr += _s12) {
    cgk(((lsr / 2) + 1), lsr) = (cg_coeff(lsr) * 0.5e+00);
  } }
}

}  // namespace lfric::physics
