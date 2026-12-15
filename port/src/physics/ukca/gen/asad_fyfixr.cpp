// asad_fyfixr (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/asad_fyfixr.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"

namespace lfric::physics::uk {

// asad_fyfixr (asad_fyfixr.f90 lines 69-135)
void asad_fyfixr(int n_points) {
  using asad_mod::y;
  using asad_mod::f;
  using asad_mod::ratio;
  using asad_mod::nlmajmin;
  using asad_mod::jpif;
  using asad_mod::moffam;
  using asad_mod::majors;
  using asad_mod::ctype;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ASAD_FYFIXR";
  [[maybe_unused]] int istart = uninit_value<int>();
  [[maybe_unused]] int iend = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int jl = uninit_value<int>();
  [[maybe_unused]] int js = uninit_value<int>();
  [[maybe_unused]] int ifam = uninit_value<int>();
  [[maybe_unused]] int imaj = uninit_value<int>();
  [[maybe_unused]] int itr = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  istart = nlmajmin(1);
  iend = nlmajmin(2);
  { const int _e1 = iend;
  for (j = istart; j <= _e1; ++j) {
    js = nlmajmin(j);
    ifam = moffam(js);
    { const int _e2 = n_points;
    for (jl = 1; jl <= _e2; ++jl) {
      y(jl, js) = (f(jl, ifam) * ratio(jl, js));
    } }
  } }
  istart = nlmajmin(3);
  iend = nlmajmin(4);
  { const int _e3 = iend;
  for (j = istart; j <= _e3; ++j) {
    js = nlmajmin(j);
    ifam = moffam(js);
    imaj = majors(ifam);
    if ((!fstreq(std::string(ctype(js)), std::string(jpif)))) {
      throw std::runtime_error("asad_fyfixr: lines 121-123 not ported (not run in the BOMEX reference)");
    } else {
      throw std::runtime_error("asad_fyfixr: lines 125-129 not ported (not run in the BOMEX reference)");
    }
  } }
  return;
}

}  // namespace lfric::physics::uk
