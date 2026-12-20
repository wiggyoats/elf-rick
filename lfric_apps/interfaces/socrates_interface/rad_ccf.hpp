// set_socrates_constants (rad_ccf, lfric_atm interface_modules): hand-written, see modules/rad_ccf.hpp.
#pragma once

#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "socrates/modules/rad_ccf.hpp"

namespace lfric::physics {

// repsilon from planet_constants_mod (call planet_constants_mod::init first).
inline void set_socrates_constants() { rad_ccf::repsilon = planet_constants_mod::repsilon; }

}  // namespace lfric::physics
