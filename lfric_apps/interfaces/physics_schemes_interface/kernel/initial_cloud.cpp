// initial_cloud_kernel_mod: set rh_crit on theta levels from the cloud namelist.
#include "interfaces/physics_schemes_interface/kernel/initial_cloud.hpp"

#include "support/kcap.hpp"
#include "science/physics_schemes/um/modules/cloud_config_mod.hpp"

namespace lfric::physics {

void initial_cloud_code(int32_t nlayers, double* rh_crit_wth, int32_t /*ndf_wth*/, int32_t /*undf_wth*/,
                        const int32_t* map_wth) {
  const auto& rh_crit = cloud_config_mod::rh_crit;
  // Fortran rh_crit_wth(map_wth(1) + k) is rh_crit_wth[map_wth[0] + k - 1]
  rh_crit_wth[map_wth[0] - 1] = rh_crit[0];
  for (int k = 1; k <= nlayers; ++k) rh_crit_wth[map_wth[0] + k - 1] = rh_crit[k - 1];
}

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  cloud_config_mod::init_rh_crit(ctx.config);
  for (int32_t cell = r.i4s("kcap_loop_start"); cell <= r.i4s("kcap_loop_stop"); ++cell)
    initial_cloud_code(r.i4s("nlayers_rh_crit"), r.r8("rh_crit_data"), r.i4s("ndf_wtheta"), r.i4s("undf_wtheta"),
                       r.i4("map_wtheta") + std::size_t(cell - 1) * r.i4s("ndf_wtheta"));
}

}  // namespace

LFRIC_KCAP_KERNEL("initial_cloud", run);

}  // namespace lfric::physics
