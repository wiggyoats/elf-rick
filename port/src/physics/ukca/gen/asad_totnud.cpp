// asad_totnud (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/asad_totnud.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/modules/ukca_config_constants_mod.hpp"

namespace lfric::physics::uk {

// asad_totnud (asad_totnud.f90 lines 54-91)
void asad_totnud(int n_points) {
  using asad_mod::tnd;
  using asad_mod::p;
  using asad_mod::t;
  using asad_mod::pmintnd;
  using asad_mod::pmin;
  using ukca_config_constants_mod::boltzmann;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ASAD_TOTNUD";
  [[maybe_unused]] int jl = uninit_value<int>();
  [[maybe_unused]] double zb = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  zb = (boltzmann * 1.0e6);
  { const int _e1 = n_points;
  for (jl = 1; jl <= _e1; ++jl) {
    tnd(jl) = (p(jl) / ((zb * t(jl))));
    pmintnd(jl) = (pmin * tnd(jl));
  } }
  return;
}

}  // namespace lfric::physics::uk
