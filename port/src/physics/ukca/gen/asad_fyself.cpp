// asad_fyself (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/asad_fyself.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"

namespace lfric::physics::uk {

// asad_fyself (asad_fyself.f90 lines 57-106)
void asad_fyself(int n_points) {
  using asad_mod::qa;
  using asad_mod::rk;
  using asad_mod::nstst;
  using asad_mod::nlstst;
  using asad_mod::nspi;
  using asad_mod::jpnr;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ASAD_FYSELF";
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int jl = uninit_value<int>();
  [[maybe_unused]] int jr = uninit_value<int>();
  [[maybe_unused]] int js = uninit_value<int>();
  [[maybe_unused]] int isp = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = nstst;
  for (j = 1; j <= _e1; ++j) {
    js = nlstst(j);
    { const int _e2 = n_points;
    for (jl = 1; jl <= _e2; ++jl) {
      qa(jl, js) = 0.0;
    } }
  } }
  { const int _e3 = jpnr;
  for (jr = 1; jr <= _e3; ++jr) {
    isp = nspi(jr, 1);
    if ((isp == nspi(jr, 2))) {
      { const int _e4 = n_points;
      for (jl = 1; jl <= _e4; ++jl) {
        qa(jl, isp) = (qa(jl, isp) + (2.0 * rk(jl, jr)));
      } }
    }
  } }
  return;
}

}  // namespace lfric::physics::uk
