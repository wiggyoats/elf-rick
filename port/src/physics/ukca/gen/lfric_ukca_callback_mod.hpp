// lfric_ukca_callback_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void bl_tracer_mix(int row_length, int rows, int bl_levels, double* r_theta_levels_p, double* r_rho_levels_p, int nlev_ent_tr_mix, int* kent_p, int* kent_dsc_p, double* surf_em_p, double* zhnl_p, double* zhsc_p, double* we_lim_p, double* t_frac_p, double* zrzi_p, double* we_lim_dsc_p, double* t_frac_dsc_p, double* zrzi_dsc_p, double* z_uv_p, double* rhokh_rdz_p, double* dtrdz_p, double* field_p);

}  // namespace lfric::physics::uk
