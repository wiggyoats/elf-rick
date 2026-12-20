// Host interface: the UM planet constants UKCA reads (planet_constants_mod). The variables are the host's, set from
// the &planet and &extrusion namelists (lfric_apps: science/physics_schemes/um/modules/planet_constants_mod.hpp);
// vkman is a copy, checked against the host's at compile time (host_module_variables.cpp in lfric_apps). UKCA's code
// is in namespace lfric::physics::uk, so it finds these names before the host's.
#pragma once

namespace lfric::physics::planet_constants_mod {
extern double cp, g, kappa, p_zero, planet_radius, r;
}  // namespace lfric::physics::planet_constants_mod

namespace lfric::physics::uk::planet_constants_mod {
using ::lfric::physics::planet_constants_mod::cp;
using ::lfric::physics::planet_constants_mod::g;
using ::lfric::physics::planet_constants_mod::kappa;
using ::lfric::physics::planet_constants_mod::p_zero;
using ::lfric::physics::planet_constants_mod::planet_radius;
using ::lfric::physics::planet_constants_mod::r;
inline constexpr double vkman = 0.4;
}  // namespace lfric::physics::uk::planet_constants_mod
