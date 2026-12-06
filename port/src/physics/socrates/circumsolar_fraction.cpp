// circumsolar_fraction (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/circumsolar_fraction.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/legendre_mod.hpp"

namespace lfric::physics {

// circumsolar_fraction (circumsolar_fraction.f90 lines 32-99)
void circumsolar_fraction(int n_profile, int* indx_p, double half_angle, double* asymmetry_factor_p, double* forward_scatter_csr_p, int nd_profile) {
  using legendre_mod::nstream;
  using legendre_mod::cos_half_angle;
  Fa<int, 1> indx(indx_p, 1, nd_profile);
  Fa<double, 1> asymmetry_factor(asymmetry_factor_p, 1, nd_profile);
  Fa<double, 1> forward_scatter_csr(forward_scatter_csr_p, 1, nd_profile);
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int ind_ang = uninit_value<int>();
  [[maybe_unused]] Fal<double, 2> p_legendre_2d; p_legendre_2d.allocate(1, 32, 1, 20);
  [[maybe_unused]] double one_minus_cos = uninit_value<double>();
  ind_ang = static_cast<int>((half_angle / 0.25));
  one_minus_cos = (1.0 - cos_half_angle(ind_ang));
  /* F2C-UNSUPPORTED (line 85): intrinsic reshape */
  throw std::runtime_error("circumsolar_fraction: line 85 not ported (intrinsic reshape)");
  {
    const auto _l15 = fview(forward_scatter_csr);
    for (int _i8 = 1; _i8 <= _l15.ext[0]; ++_i8)
      _l15.at(_i8) = 0.0;
  }
  { const int _e16 = (nstream - 1);
  for (k = 2; k <= _e16; ++k) {
    { const int _e17 = n_profile;
    for (l = 1; l <= _e17; ++l) {
      forward_scatter_csr(indx(l)) = (forward_scatter_csr(indx(l)) + (fipow(asymmetry_factor(indx(l)), ((k - 1))) * ((p_legendre_2d((k - 1), ind_ang) - p_legendre_2d((k + 1), ind_ang)))));
    } }
  } }
  { const int _e18 = n_profile;
  for (l = 1; l <= _e18; ++l) {
    forward_scatter_csr(indx(l)) = (0.5 * ((one_minus_cos + forward_scatter_csr(indx(l)))));
  } }
}

}  // namespace lfric::physics
