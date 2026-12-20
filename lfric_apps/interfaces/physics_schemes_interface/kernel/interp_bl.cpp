// interp_bl_kernel_mod (lfric_atm), ported bit for bit.
#include "interfaces/physics_schemes_interface/kernel/interp_bl.hpp"

#include "support/kcap.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"

namespace lfric::physics {

void interp_bl_code(int32_t, const double* rhokm_bl, const double* surf_interp, const double* ngstress_bl,
                    const double* wetrho_in_w3, double* rhokm_w2, double* surf_interp_w2, double* ngstress_w2,
                    double* wetrho_in_w2, const double* w2_rmultiplicity, int32_t, int32_t, const int32_t* map_wth,
                    int32_t, int32_t, const int32_t* map_surf, int32_t, int32_t, const int32_t* map_w3, int32_t,
                    int32_t, const int32_t* map_w2, int32_t, int32_t, const int32_t* map_w2_2d) {
  const int bl_levels = nlsizes_namelist_mod::bl_levels;
  constexpr int n_surf_interp = 11;  // jules_control_init_mod

  // Fortran f(i) is f[i - 1].
  for (int df = 1; df <= 4; ++df) {
    for (int k = 0; k <= n_surf_interp - 1; ++k) {
      surf_interp_w2[map_w2_2d[df - 1] + k - 1] =
          surf_interp_w2[map_w2_2d[df - 1] + k - 1] +
          w2_rmultiplicity[map_w2[df - 1] - 1] * surf_interp[map_surf[0] + k - 1];
    }

    for (int k = 0; k <= bl_levels - 1; ++k) {
      rhokm_w2[map_w2[df - 1] + k - 1] =
          rhokm_w2[map_w2[df - 1] + k - 1] + w2_rmultiplicity[map_w2[df - 1] + k - 1] * rhokm_bl[map_wth[0] + k - 1];
      wetrho_in_w2[map_w2[df - 1] + k - 1] = wetrho_in_w2[map_w2[df - 1] + k - 1] +
                                             w2_rmultiplicity[map_w2[df - 1] + k - 1] * wetrho_in_w3[map_w3[0] + k - 1];
    }

    for (int k = 1; k <= bl_levels - 1; ++k) {
      ngstress_w2[map_w2[df - 1] + k - 1] = ngstress_w2[map_w2[df - 1] + k - 1] +
                                            w2_rmultiplicity[map_w2[df - 1] + k - 1] * ngstress_bl[map_wth[0] + k - 1];
    }
  }
}

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  nlsizes_namelist_mod::init_bl_levels(ctx.config);

  const int32_t ndf_wth = r.i4s("ndf_wtheta"), ndf_surf = r.i4s("ndf_ads1_surf_interp"), ndf_w3 = r.i4s("ndf_w3"),
                ndf_w2 = r.i4s("ndf_w2"), ndf_w2_2d = r.i4s("ndf_as1_surf_interp_w2");
  for (int32_t cell = r.i4s("kcap_loop_start"); cell <= r.i4s("kcap_loop_stop"); ++cell)
    interp_bl_code(r.i4s("nlayers_rhokm_bl"), r.r8("rhokm_bl_data"), r.r8("surf_interp_data"),
                   r.r8("ngstress_bl_data"), r.r8("wetrho_in_w3_data"), r.r8("rhokm_w2_data"),
                   r.r8("surf_interp_w2_data"), r.r8("ngstress_w2_data"), r.r8("wetrho_in_w2_data"),
                   r.r8("w2_rmultiplicity_data"), ndf_wth, r.i4s("undf_wtheta"),
                   r.i4("map_wtheta") + (cell - 1) * ndf_wth, ndf_surf, r.i4s("undf_ads1_surf_interp"),
                   r.i4("map_ads1_surf_interp") + (cell - 1) * ndf_surf, ndf_w3, r.i4s("undf_w3"),
                   r.i4("map_w3") + (cell - 1) * ndf_w3, ndf_w2, r.i4s("undf_w2"),
                   r.i4("map_w2") + (cell - 1) * ndf_w2, ndf_w2_2d, r.i4s("undf_as1_surf_interp_w2"),
                   r.i4("map_as1_surf_interp_w2") + (cell - 1) * ndf_w2_2d);
}

}  // namespace

LFRIC_KCAP_KERNEL("interp_bl", run);

}  // namespace lfric::physics
