// pc2_hom_conv (UM large_scale_cloud/pc2_hom_conv.f90): PC2 homogeneous forcing
// and turbulence (non-updating), as called by the convection coupling.
#pragma once

namespace lfric::physics {

// Arrays are (npnts, 1) (tdims i = 1..npnts, j = 1), Fortran element i is array[i-1].
void pc2_hom_conv(const double* p_theta_levels, double timestep, const double* t, const double* q,
                  const double* qcl, const double* cf, const double* cfl, const double* cff, const double* dtin,
                  const double* dqin, const double* dqclin, const double* dpdt, const double* dcflin, double* dtpc2,
                  double* dqpc2, double* dqclpc2, double* dcfpc2, double* dcflpc2, double pc2mixingrate,
                  double dbsdtbs1, int npnts);

}  // namespace lfric::physics
