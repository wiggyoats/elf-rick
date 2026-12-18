// ukca_inddep (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_inddep.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/modules/ukca_chem_defs_mod.hpp"

namespace lfric::physics::uk {

// ukca_inddep (ukca_inddep.f90 lines 49-96)
void ukca_inddep() {
  using asad_mod::depvel;
  using asad_mod::jddepc;
  using asad_mod::jddept;
  using asad_mod::jpdd;
  using ukca_chem_defs_mod::depvel_defs;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_INDDEP";
  [[maybe_unused]] int errcode = uninit_value<int>();
  [[maybe_unused]] int ns = uninit_value<int>();
  [[maybe_unused]] int nt = uninit_value<int>();
  [[maybe_unused]] int nc = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if ((depvel_defs.size() != depvel.size())) {
    throw std::runtime_error("ukca_inddep: lines 81-83 not ported (not run in the BOMEX reference)");
  }
  { const int _e1 = jpdd;
  for (ns = 1; ns <= _e1; ++ns) {
    { const int _e2 = jddepc;
    for (nc = 1; nc <= _e2; ++nc) {
      { const int _e3 = jddept;
      for (nt = 1; nt <= _e3; ++nt) {
        depvel(nt, nc, ns) = depvel_defs(nt, nc, ns);
      } }
    } }
  } }
  return;
}

}  // namespace lfric::physics::uk
