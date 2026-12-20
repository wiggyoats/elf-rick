// diff_albedo_basis (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/diff_albedo_basis.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_ccf.hpp"

namespace lfric::physics {

// diff_albedo_basis (diff_albedo_basis.f90 lines 35-134)
void diff_albedo_basis(int n_brdf_basis_fnc, int ls_brdf_trunc, double* f_brdf_p, double* uplm_zero_p, double* diffuse_alb_basis_p, int nd_brdf_basis_fnc, int nd_brdf_trunc, int nd_sph_coeff) {
  using rad_ccf::pi;
  Fa<double, 4> f_brdf(f_brdf_p, 1, nd_brdf_basis_fnc, 0, (nd_brdf_trunc / 2), 0, (nd_brdf_trunc / 2), 0, nd_brdf_trunc);
  Fa<double, 1> uplm_zero(uplm_zero_p, 1, nd_sph_coeff);
  Fa<double, 1> diffuse_alb_basis(diffuse_alb_basis_p, 1, nd_brdf_basis_fnc);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "DIFF_ALBEDO_BASIS";
  [[maybe_unused]] int lsr = uninit_value<int>();
  [[maybe_unused]] int lsr_p = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] Fal<double, 1> factor; factor.allocate(1, (nd_brdf_trunc + 1));
  [[maybe_unused]] Fal<double, 1> sum_p; sum_p.allocate(1, (nd_brdf_trunc + 1));
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = n_brdf_basis_fnc;
  for (j = 1; j <= _e1; ++j) {
    diffuse_alb_basis(j) = 0.0e+00;
    { const int _e2 = (ls_brdf_trunc + 1); const int _s3 = 2;
    for (lsr_p = 1; _s3 > 0 ? lsr_p <= _e2 : lsr_p >= _e2; lsr_p += _s3) {
      factor(lsr_p) = ((uplm_zero(lsr_p) * static_cast<double>((1 - (2 * ((lsr_p - 1) % 2))))) / static_cast<double>((((lsr_p - 2)) * ((lsr_p + 1)))));
    } }
    { const int _e4 = (ls_brdf_trunc + 1); const int _s5 = 2;
    for (lsr = 1; _s5 > 0 ? lsr <= _e4 : lsr >= _e4; lsr += _s5) {
      sum_p(lsr) = 0.0e+00;
      { const int _e6 = (ls_brdf_trunc + 1); const int _s7 = 2;
      for (lsr_p = 1; _s7 > 0 ? lsr_p <= _e6 : lsr_p >= _e6; lsr_p += _s7) {
        sum_p(lsr) = (sum_p(lsr) + (factor(lsr_p) * f_brdf(j, (((lsr - 1)) / 2), (((lsr_p - 1)) / 2), 0)));
      } }
      diffuse_alb_basis(j) = (diffuse_alb_basis(j) + ((sum_p(lsr) * uplm_zero(lsr)) / static_cast<double>((((lsr - 2)) * ((lsr + 1))))));
    } }
    diffuse_alb_basis(j) = ((diffuse_alb_basis(j) * 4.0e+00) * pi);
  } }
}

}  // namespace lfric::physics
