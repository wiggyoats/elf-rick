// asad_fyself (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/asad_fyself.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics::uk {

// asad_fyself (asad_fyself.f90 lines 57-106)
void asad_fyself(int n_points) {
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ASAD_FYSELF";
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int jl = uninit_value<int>();
  [[maybe_unused]] int jr = uninit_value<int>();
  [[maybe_unused]] int js = uninit_value<int>();
  [[maybe_unused]] int isp = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  throw std::runtime_error("asad_fyself: lines 84-105 not ported (not run in the BOMEX reference)");
}

}  // namespace lfric::physics::uk
