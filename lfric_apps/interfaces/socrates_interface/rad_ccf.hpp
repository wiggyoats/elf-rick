// set_socrates_constants (rad_ccf, lfric_atm interface_modules): hand-written, see modules/rad_ccf.hpp.
#pragma once

#include "physics/socrates/modules/rad_ccf.hpp"

namespace lfric::physics {

inline void set_socrates_constants() { rad_ccf::set_socrates_constants(); }

}  // namespace lfric::physics
