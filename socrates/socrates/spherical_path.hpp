// spherical_path (SOCRATES)
#pragma once

#include <string>

#include "socrates/fio.hpp"
#include "socrates/def_atm.hpp"
#include "socrates/def_bound.hpp"
#include "socrates/def_dimen.hpp"
#include "socrates/def_spherical_geometry.hpp"

namespace lfric::physics {

void spherical_path(strdim& dimen, stratm& atm, strbound& bound, strsphgeo& sph);

}  // namespace lfric::physics
