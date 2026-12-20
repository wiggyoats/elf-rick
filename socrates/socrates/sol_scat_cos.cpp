// sol_scat_cos (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/sol_scat_cos.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

// sol_scat_cos (sol_scat_cos.f90 lines 35-100)
void sol_scat_cos(int n_profile, int n_direction, double* mu_0_p, double* direction_p, double* cos_sol_view_p, int nd_profile, int nd_direction) {
  Fa<double, 1> mu_0(mu_0_p, 1, nd_profile);
  Fa<double, 3> direction(direction_p, 1, nd_profile, 1, nd_direction, 1, 2);
  Fa<double, 2> cos_sol_view(cos_sol_view_p, 1, nd_profile, 1, nd_direction);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "SOL_SCAT_COS";
  [[maybe_unused]] int id = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = n_direction;
  for (id = 1; id <= _e1; ++id) {
    { const int _e2 = n_profile;
    for (l = 1; l <= _e2; ++l) {
      cos_sol_view(l, id) = ((-(mu_0(l) * direction(l, id, 1))) + (std::sqrt((((1.0e+00 - (mu_0(l) * mu_0(l)))) * ((1.0e+00 - (direction(l, id, 1) * direction(l, id, 1)))))) * std::cos(direction(l, id, 2))));
    } }
  } }
}

}  // namespace lfric::physics
