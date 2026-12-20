// Bridge to planet_config_mod's p_zero and kappa (= rd / cp), which the planet constants mirror holds.
#pragma once

#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"

namespace lfric::physics::uk::planet_config_mod {

inline double& p_zero = ::lfric::physics::planet_constants_mod::p_zero;
inline double& kappa = ::lfric::physics::planet_constants_mod::kappa;

}  // namespace lfric::physics::uk::planet_config_mod
