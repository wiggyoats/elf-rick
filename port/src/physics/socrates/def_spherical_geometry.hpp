// def_spherical_geometry (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_dimen.hpp"

namespace lfric::physics {

struct strsphcommon {
  Fal<int, 2> path_base;
  Fal<double, 3> path;
  Fal<double, 2> path_div;
  Fal<double, 3> trans_0_cloud;
  Fal<double, 2> flux_inc_direct;
  Fal<double, 2> adjust_solar_ke;
};

struct strsphcomp {
  Fal<double, 2> trans_0;
  Fal<double, 2> flux_direct;
  Fal<double, 2> flux_direct_div;
};

struct strsphgeo {
  strsphcommon common;
  strsphcomp clear;
  strsphcomp allsky;
};

void allocate_sph(strsphgeo& sph, strdim& dimen);
void deallocate_sph(strsphgeo& sph);

}  // namespace lfric::physics
