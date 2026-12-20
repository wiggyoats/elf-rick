// pc2_hom_conv (UM large_scale_cloud/pc2_hom_conv.f90). The code is in pc2_hom_conv_col.hpp, shared with the device kernel.
#include "science/physics_schemes/um/pc2_hom_conv.hpp"

#include "science/physics_schemes/um/modules/qsat_data_real64_mod.hpp"
#include "science/physics_schemes/um/pc2_hom_conv_col.hpp"

namespace lfric::physics {

void pc2_hom_conv(const double* p_theta_levels, double timestep, const double* t, const double* q,
                  const double* qcl, const double* cf, const double* cfl, const double* cff, const double* dtin,
                  const double* dqin, const double* dqclin, const double* dpdt, const double* dcflin, double* dtpc2,
                  double* dqpc2, double* dqclpc2, double* dcfpc2, double* dcflpc2, double pc2mixingrate,
                  double dbsdtbs1, int npnts) {
  const Pc2HomConvCfg cfg = Pc2HomConvCfg::make(qsat_data_real64_mod::es_wat);
  pc2_hom_conv_col(cfg, p_theta_levels, timestep, t, q, qcl, cf, cfl, cff, dtin, dqin, dqclin, dpdt, dcflin, dtpc2,
                   dqpc2, dqclpc2, dcfpc2, dcflpc2, pc2mixingrate, dbsdtbs1, npnts);
}

}  // namespace lfric::physics
