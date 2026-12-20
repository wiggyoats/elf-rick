// casim_conv_inc_kernel_mod: a negative convective ice increment is taken from the snow (CASIM's separate ice
// and snow). The model applies it inline in pc2_conv_coupling_alg (atm_physics.cpp); this is the kcap runner.
#include "physics/kcap.hpp"

namespace lfric::physics {

namespace {

void run(kcap::Record& r, const kcap::Context&) {
  const int nlayers = r.i4s("nlayers_mr");
  const int ndf_wth = r.i4s("ndf_wtheta"), undf_wth = r.i4s("undf_wtheta");
  const int32_t* map_wth = r.i4("map_wtheta");
  double* m_ci = r.r8("mr_data");
  double* m_s = r.r8("mr_1_data");
  const int np = undf_wth / (nlayers + 1);
  for (int cell = 1; cell <= np; ++cell) {
    const int wb = map_wth[(cell - 1) * ndf_wth] - 1;
    for (int k = 0; k <= nlayers; ++k) {
      if (m_ci[wb + k] < 0.0) {
        m_s[wb + k] = m_s[wb + k] + m_ci[wb + k];
        m_ci[wb + k] = 0.0;
      }
    }
  }
}

}  // namespace

LFRIC_KCAP_KERNEL("casim_conv_inc", run);

}  // namespace lfric::physics
