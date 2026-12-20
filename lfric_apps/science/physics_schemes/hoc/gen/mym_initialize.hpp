// mym_initialize (HoC boundary layer and Smith cloud)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"

namespace lfric::physics::hoc {

void mym_initialize(int bl_levels, double* z_uv_p, double* z_tq_p, double* dbdz_p, double* dvdzm_p, double* dtldzm_p, double* dqwdzm_p, double* fqw_p, double* ftl_p, double* u_s_p, double* r_mosurf_p, double* fb_surf_p, double* delta_smag_p, double* e_trb_p, double* tsq_p, double* qsq_p, double* cov_p);

}  // namespace lfric::physics::hoc
