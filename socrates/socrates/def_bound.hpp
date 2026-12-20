// def_bound (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_dimen.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

struct strbound {
  Fal<double, 1> zen_0;
  Fal<double, 1> azim_0;
  Fal<double, 1> solar_irrad;
  Fal<double, 2> lit;
  Fal<double, 2> cos_zen;
  int n_brdf_basis_fnc;
  Fal<double, 3> rho_alb;
  Fal<double, 4> f_brdf;
  Fal<double, 1> t_ground;
  Fal<double, 2> flux_ground;
  Fal<double, 1> orog_corr;
  int n_point_tile;
  int n_tile;
  Fal<int, 1> list_tile;
  Fal<double, 4> rho_alb_tile;
  Fal<double, 2> frac_tile;
  Fal<double, 2> t_tile;
  Fal<double, 3> flux_tile;
};

void deallocate_bound(strbound& bound);
void allocate_bound(strbound& bound, strdim& dimen, strspecdata& sp);

}  // namespace lfric::physics
