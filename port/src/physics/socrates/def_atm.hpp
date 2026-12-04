// def_atm (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_dimen.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

struct stratm {
  int n_profile;
  int n_layer;
  Fal<double, 1> lon;
  Fal<double, 1> lat;
  int n_direction;
  int n_viewing_level;
  Fal<double, 3> direction;
  Fal<double, 1> viewing_level;
  Fal<double, 2> mass;
  Fal<double, 2> density;
  Fal<double, 2> p;
  Fal<double, 2> p_level;
  Fal<double, 2> t;
  Fal<double, 2> t_level;
  Fal<double, 2> r_layer;
  Fal<double, 2> r_level;
  Fal<double, 3> gas_mix_ratio;
};

void deallocate_atm(stratm& atm);
void allocate_atm(stratm& atm, strdim& dimen, strspecdata& sp);

}  // namespace lfric::physics
