// ukca_environment_rdim_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_environment_rdim_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics::uk {

// set_env_2d_from_0d_real (ukca_environment_rdim_mod.f90 lines 271-421)
void set_env_2d_from_0d_real(std::string varname, int i_field, double field_data, int& error_code) {
  const std::string routinename = "SET_ENV_2D_FROM_0D_REAL";
  [[maybe_unused]] int i1 = uninit_value<int>();
  [[maybe_unused]] int i2 = uninit_value<int>();
  [[maybe_unused]] int j1 = uninit_value<int>();
  [[maybe_unused]] int j2 = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  throw std::runtime_error("set_env_2d_from_0d_real: lines 305-420 not ported (not run in the BOMEX reference)");
}

}  // namespace lfric::physics::uk
