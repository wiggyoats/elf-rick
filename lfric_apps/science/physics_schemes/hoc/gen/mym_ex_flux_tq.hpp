// mym_ex_flux_tq (HoC boundary layer and Smith cloud)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"

namespace lfric::physics::hoc {

void mym_ex_flux_tq(int bl_levels, double* tl_p, double* qw_p, double* rhokh_p, double* rhogamt_p, double* rhogamq_p, double* rdz_p, double* ftl_p, double* fqw_p);

}  // namespace lfric::physics::hoc
