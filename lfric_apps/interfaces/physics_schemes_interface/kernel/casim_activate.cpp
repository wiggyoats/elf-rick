// casim_activate_kernel_mod: CASIM droplet-number activation (with taper curves).
#include "interfaces/physics_schemes_interface/kernel/casim_activate.hpp"

#include <cmath>

#include "support/fortran.hpp"
#include "support/kcap.hpp"
#include "jules/host/stochastic_physics_run_mod.hpp"

namespace lfric::physics {

void casim_activate_code(int32_t nlayers, const double* m_cl, const double* cf_liq,
                         const double* height_wth, double* nl_mphys, int32_t ndf_wth, int32_t undf_wth,
                         const int32_t* map_wth, bool droplet_tpr, double ndrop_surf_local, double z_surf) {
  constexpr double upw_tap_strt = 2000.0;      // m
  constexpr double refoldlen = 0.0004;         // m^-1
  constexpr double fixed_cloud_number = 150.0e6;
  constexpr double min_drop_casim = 1.0e3;
  constexpr double ql_tidy = 1.0e-10;
  const int np = nlayers > 0 ? undf_wth / (nlayers + 1) : 0;
  for (int i = 1; i <= np; ++i) {
    const int base = map_wth[(i - 1) * ndf_wth];  // map_wth(1,i), 1-based
    const double h1 = height_wth[base];            // height_wth(map + 1)
    for (int k = 1; k <= nlayers; ++k) {
      const int j = base + k - 1;
      if (m_cl[j] > ql_tidy) {
        nl_mphys[j] = fixed_cloud_number * cf_liq[j];
        if (droplet_tpr) {
          const double dz = height_wth[j] - h1;
          if (dz < z_surf)
            nl_mphys[j] = ndrop_surf_local + (nl_mphys[j] - ndrop_surf_local) * dz / z_surf;
          if (dz > upw_tap_strt) {
            nl_mphys[j] = nl_mphys[j] * std::exp(-(dz - upw_tap_strt) * refoldlen);
            nl_mphys[j] = fmax2(nl_mphys[j], min_drop_casim);
          }
        }
      } else {
        nl_mphys[j] = 0.0;
      }
    }
    nl_mphys[base - 1] = nl_mphys[base];  // level-0 increment
  }
}

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  const bool droplet_tpr = ctx.config.get_logical("microphysics", "droplet_tpr", false);
  // ndrop_surf and z_surf are in the namelist (and used) only with droplet_tpr
  const double ndrop_surf = droplet_tpr ? ctx.config.get_real("microphysics", "ndrop_surf") : 0.0;
  const double z_surf = droplet_tpr ? ctx.config.get_real("microphysics", "z_surf") : 0.0;
  namespace rp = lfric::physics::stochastic_physics_run_mod;
  const double ndrop_surf_local = rp::l_rp2 ? rp::ndrop_surf_rp[rp::rp_idx - 1] : ndrop_surf;
  casim_activate_code(r.i4s("nlayers_mr"), r.r8("mr_data"), r.r8("cf_liq_data"), r.r8("height_wth_data"),
                      r.r8("nl_mphys_data"), r.i4s("ndf_wtheta"), r.i4s("undf_wtheta"), r.i4("map_wtheta"),
                      droplet_tpr, ndrop_surf_local, z_surf);
}

}  // namespace

LFRIC_KCAP_KERNEL("casim_activate", run);

}  // namespace lfric::physics
