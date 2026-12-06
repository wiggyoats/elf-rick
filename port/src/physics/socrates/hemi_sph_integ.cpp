// hemi_sph_integ (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/hemi_sph_integ.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_ccf.hpp"

namespace lfric::physics {

// hemi_sph_integ (hemi_sph_integ.f90 lines 42-107)
void hemi_sph_integ(int ls_trunc, int ms, double* uplm_zero_p, double* kappa_p, int nd_max_order) {
  using rad_ccf::pi;
  Fa<double, 1> uplm_zero(uplm_zero_p, 1, ((ls_trunc + 1) - ms));
  Fa<double, 2> kappa(kappa_p, 1, (nd_max_order / 2), 1, (nd_max_order / 2));
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "HEMI_SPH_INTEG";
  [[maybe_unused]] int lsr_p = uninit_value<int>();
  [[maybe_unused]] int lsr = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = ((ls_trunc + 1) - ms); const int _s2 = 2;
  for (lsr_p = 2; _s2 > 0 ? lsr_p <= _e1 : lsr_p >= _e1; lsr_p += _s2) {
    { const int _e3 = (ls_trunc - ms); const int _s4 = 2;
    for (lsr = 1; _s4 > 0 ? lsr <= _e3 : lsr >= _e3; lsr += _s4) {
      kappa((lsr_p / 2), (((lsr + 1)) / 2)) = (((((2.0e+00 * pi) * static_cast<double>((1 - (2 * (lsr_p % 2))))) * uplm_zero(lsr)) * uplm_zero(lsr_p)) / static_cast<double>((((lsr - lsr_p)) * ((((lsr + lsr_p) - 1) + (2 * ms))))));
    } }
  } }
}

}  // namespace lfric::physics
