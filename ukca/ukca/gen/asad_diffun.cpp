// asad_diffun (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/asad_diffun.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/gen/asad_prls.hpp"

namespace lfric::physics::uk {

// asad_diffun (asad_diffun.f90 lines 86-164)
void asad_diffun(int kl) {
  using asad_mod::fdot;
  using asad_mod::ydot;
  using asad_mod::prod;
  using asad_mod::slos;
  using asad_mod::linfam;
  using asad_mod::nodd;
  using asad_mod::moffam;
  using asad_mod::madvtr;
  using asad_mod::nf;
  using asad_mod::nlf;
  using asad_mod::jpcspf;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ASAD_DIFFUN";
  [[maybe_unused]] int ifam = uninit_value<int>();
  [[maybe_unused]] int itr = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int jl = uninit_value<int>();
  [[maybe_unused]] int jtr = uninit_value<int>();
  [[maybe_unused]] int js = uninit_value<int>();
  [[maybe_unused]] lg gfam = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg gtr = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  static lg gdepem = true;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = jpcspf;
  for (jtr = 1; jtr <= _e1; ++jtr) {
    { const int _e2 = kl;
    for (jl = 1; jl <= _e2; ++jl) {
      fdot(jl, jtr) = 0.0;
    } }
  } }
  asad_prls(kl, nf, ptr(nlf), gdepem);
  { const int _e3 = nf;
  for (j = 1; j <= _e3; ++j) {
    js = nlf(j);
    ifam = moffam(js);
    itr = madvtr(js);
    gfam = (ifam != 0);
    gtr = (itr != 0);
    { const int _e4 = kl;
    for (jl = 1; jl <= _e4; ++jl) {
      ydot(jl, js) = (prod(jl, js) - slos(jl, js));
      if ((gfam && (((!gtr) || (gtr && linfam(jl, itr)))))) fdot(jl, ifam) = (fdot(jl, ifam) + (nodd(js) * ydot(jl, js)));
      if (gtr) fdot(jl, itr) = ydot(jl, js);
    } }
  } }
  return;
}

}  // namespace lfric::physics::uk
