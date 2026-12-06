// def_qy (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

struct strqy {
  Fal<double, 3> qy;
};

void allocate_qy(strqy& photol, int n_profile, int n_layer, int n_wl);

}  // namespace lfric::physics
