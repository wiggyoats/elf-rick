// Mirror of timestepping_config_mod (LFRic): the items the JULES implicit kernel uses.
#pragma once

#include <stdexcept>
#include <string>

#include "infrastructure/namelist.hpp"

namespace lfric::physics::timestepping_config_mod {

constexpr int method_semi_implicit = 1, method_rk = 2, method_jules = 3, method_tr_bdf2 = 4;  // (values are only compared)
inline int outer_iterations = 0;
inline int method = 0;

// From the &timestepping namelist (idempotent).
inline void init(const lfric::NamelistFile& nml) {
  outer_iterations = nml.get_int("timestepping", "outer_iterations");
  const std::string m = nml.get_string("timestepping", "method");
  if (m == "semi_implicit") method = method_semi_implicit;
  else if (m == "rk") method = method_rk;
  else if (m == "jules") method = method_jules;
  else if (m == "tr_bdf2") method = method_tr_bdf2;
  else throw std::runtime_error("timestepping_config_mod: method " + m + " not ported");
}

}  // namespace lfric::physics::timestepping_config_mod
