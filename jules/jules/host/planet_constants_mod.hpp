// Host interface: the UM planet constants JULES reads (planet_constants_mod). The variables are the host's, set from
// the &planet namelist (lfric_apps: science/physics_schemes/um/modules/planet_constants_mod.hpp); the parameters are
// copies, checked against the host's at compile time (host_module_variables.cpp in lfric_apps).
#pragma once

namespace lfric::physics::planet_constants_mod {
extern double c_virtual, cp, g, grcp, ls, r, repsilon;
}  // namespace lfric::physics::planet_constants_mod

namespace lfric::physics::jules_host::planet_constants_mod {
using ::lfric::physics::planet_constants_mod::c_virtual;
using ::lfric::physics::planet_constants_mod::cp;
using ::lfric::physics::planet_constants_mod::g;
using ::lfric::physics::planet_constants_mod::grcp;
using ::lfric::physics::planet_constants_mod::ls;
using ::lfric::physics::planet_constants_mod::r;
using ::lfric::physics::planet_constants_mod::repsilon;
inline constexpr double rv = 461.51;  // gas_constant_h2o
inline constexpr double vkman = 0.4;
}  // namespace lfric::physics::jules_host::planet_constants_mod
