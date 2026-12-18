// glomap_clim_calc_aird_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/glomap_clim_calc_aird_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/chemistry_constants_mod.hpp"

namespace lfric::physics::uk {

// glomap_clim_calc_aird (glomap_clim_calc_aird_mod.f90 lines 40-95)
void glomap_clim_calc_aird(int n_points, double* p_theta_levels_1d_p, double* t_theta_levels_1d_p, double* aird_p) {
  using chemistry_constants_mod::boltzmann;
  V1<double> p_theta_levels_1d{p_theta_levels_1d_p, 1};
  V1<double> t_theta_levels_1d{t_theta_levels_1d_p, 1};
  V1<double> aird{aird_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "GLOMAP_CLIM_CALC_AIRD";
  [[maybe_unused]] int loop = uninit_value<int>();
  [[maybe_unused]] double boltzmann_times_million = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  boltzmann_times_million = (boltzmann * 1000000.0);
  { const int _e1 = n_points;
  for (loop = 1; loop <= _e1; ++loop) {
    aird(loop) = (p_theta_levels_1d(loop) / ((t_theta_levels_1d(loop) * boltzmann_times_million)));
  } }
  return;
}

}  // namespace lfric::physics::uk
