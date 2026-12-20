// pc2_checks (UM large_scale_cloud/pc2_checks.f90), ported bit for bit for
// the options the BOMEX case uses. The column code is in pc2_checks_col.hpp (shared with the device kernel).
#include "science/physics_schemes/um/pc2_checks.hpp"

#include <stdexcept>
#include <vector>

#include "science/physics_schemes/um/modules/qsat_data_real64_mod.hpp"
#include "science/physics_schemes/um/pc2_checks_col.hpp"

namespace lfric::physics {

void pc2_checks(const double* p_theta_levels, const double* p_rho_levels, double* t, double* cf, double* cfl,
                double* cff, double* q, double* qcl, double* qcf, bool l_mixing_ratio, int row_length, int rows,
                int model_levels, double* qcf2) {
  if (row_length != 1 || rows != 1) throw std::runtime_error("pc2_checks: only single columns ported");
  const Pc2ChecksCfg cfg = Pc2ChecksCfg::make(l_mixing_ratio, qsat_data_real64_mod::es_wat);
  std::vector<double> qc_max(model_levels + 1);
  pc2_checks_col(cfg, p_theta_levels, p_rho_levels, t, cf, cfl, cff, q, qcl, qcf, model_levels, qcf2, qc_max.data());
}

}  // namespace lfric::physics
