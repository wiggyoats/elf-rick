// spherical_path (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_atm.hpp"
#include "physics/socrates/def_bound.hpp"
#include "physics/socrates/def_dimen.hpp"
#include "physics/socrates/def_spherical_geometry.hpp"

namespace lfric::physics {

void spherical_path(strdim& dimen, stratm& atm, strbound& bound, strsphgeo& sph);

}  // namespace lfric::physics
