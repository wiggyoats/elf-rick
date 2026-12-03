// pc2_homog_plus_turb_mod (UM): PC2 homogeneous forcing and turbulence.
#pragma once

namespace lfric::physics {

// pc2_homog_plus_turb for a single column (row_length = rows = 1); the 3-D
// arrays are 1-D over levels.
void pc2_homog_plus_turb(const double* p_theta_levels, int nlevels, double timestep, double* t, double* cf,
                         double* cfl, double* cff, double* q, double* qcl, const double* dtdt, const double* dqdt,
                         const double* dldt, const double* dpdt, double dbsdtbs0, double dbsdtbs1,
                         bool l_mixing_ratio);

}  // namespace lfric::physics
