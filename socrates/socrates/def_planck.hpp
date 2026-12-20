// def_planck (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_dimen.hpp"

namespace lfric::physics {

struct strplanck {
  Fal<double, 2> flux;
  Fal<double, 2> diff;
  Fal<double, 2> diff_2;
  Fal<double, 1> flux_ground;
  Fal<double, 2> flux_tile;
  Fal<double, 2> radiance;
};

void allocate_planck(strplanck& planck, strdim& dimen);
void deallocate_planck(strplanck& planck);

}  // namespace lfric::physics
