// ukca_inwdep (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_inwdep.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/modules/ukca_chem_defs_mod.hpp"
#include "physics/ukca/modules/ukca_chem_offline.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"

namespace lfric::physics::uk {

// ukca_inwdep (ukca_inwdep.f90 lines 51-112)
void ukca_inwdep() {
  using asad_mod::kd298;
  using asad_mod::k298;
  using asad_mod::ddhr;
  using asad_mod::dhr;
  using asad_mod::ct_k298;
  using asad_mod::ct_kd298;
  using asad_mod::ct_ddhr;
  using asad_mod::ct_dhr;
  using asad_mod::jpdw;
  using ukca_chem_defs_mod::henry_defs;
  using ukca_chem_offline::henry_defs_const;
  using ukca_chem_offline::nwet_constant;
  using ukca_config_specification_mod::ukca_config;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_INWDEP";
  [[maybe_unused]] int errcode = uninit_value<int>();
  [[maybe_unused]] int ns = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if ((henry_defs.size() != (jpdw * 6))) {
    throw std::runtime_error("ukca_inwdep: lines 82-84 not ported (not run in the BOMEX reference)");
  }
  { const int _e1 = jpdw;
  for (ns = 1; ns <= _e1; ++ns) {
    k298(ns) = henry_defs(1, ns);
    dhr(ns) = henry_defs(2, ns);
    kd298(ns, 1) = henry_defs(3, ns);
    ddhr(ns, 1) = henry_defs(4, ns);
    kd298(ns, 2) = henry_defs(5, ns);
    ddhr(ns, 2) = henry_defs(6, ns);
  } }
  if ((ukca_config.l_ukca_offline || ukca_config.l_ukca_offline_be)) {
    if ((nwet_constant > 0)) {
      { const int _e2 = nwet_constant;
      for (ns = 1; ns <= _e2; ++ns) {
        ct_k298(ns) = henry_defs_const(1, ns);
        ct_dhr(ns) = henry_defs_const(2, ns);
        ct_kd298(ns, 1) = henry_defs_const(3, ns);
        ct_ddhr(ns, 1) = henry_defs_const(4, ns);
        ct_kd298(ns, 2) = henry_defs_const(5, ns);
        ct_ddhr(ns, 2) = henry_defs_const(6, ns);
      } }
    }
  }
  return;
}

}  // namespace lfric::physics::uk
