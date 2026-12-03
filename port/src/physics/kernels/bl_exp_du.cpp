// bl_exp_du_kernel_mod (lfric_atm), ported bit for bit.
#include "physics/kernels/bl_exp_du.hpp"

#include <algorithm>
#include <cstdlib>
#include <vector>

#include "physics/fortran.hpp"
#include "physics/jules/modules/jules_surface_mod.hpp"
#include "physics/kcap.hpp"
#include "physics/um/ex_flux_uv.hpp"
#include "physics/um/farray.hpp"
#include "physics/um/modules/bl_option_mod.hpp"
#include "physics/um/modules/nlsizes_namelist_mod.hpp"
#include "physics/um/modules/sci_face_selector_support_mod.hpp"

namespace lfric::physics {

using sci_face_selector_support_mod::face_from_face_selector;

void bl_exp_du_code(int32_t, int32_t nfaces, double* tau, double* tau_land, double* tau_ssi, const double* rhokm,
                    const double* rdz, const double* u_physics, const double* surf_interp, const double* ngstress,
                    const double* fd_tau, const double* sea_current, const int32_t* face_selector_ew,
                    const int32_t* face_selector_ns, int32_t, int32_t, const int32_t* map_half, int32_t, int32_t,
                    const int32_t* map_2d, int32_t, int32_t, const int32_t* map_full, int32_t, int32_t,
                    const int32_t* map_rdz, int32_t, int32_t, const int32_t* map_surf, int32_t, int32_t,
                    const int32_t* map_curr, int32_t, int32_t, const int32_t* map_w3_2d) {
  const int bl_levels = nlsizes_namelist_mod::bl_levels;
  using jules_surface_mod::formdrag;
  // Fortran f(i) is f[i - 1]; the kernel's formdrag is the config enum, here from the UM value.
  const bool formdrag_dist_drag = formdrag == jules_surface_mod::explicit_stress;

  int total_faces;
  if (nfaces == 1) total_faces = 1;
  else total_faces = std::abs(face_selector_ew[map_w3_2d[0] - 1]) + std::abs(face_selector_ns[map_w3_2d[0] - 1]);

  // arrays 0:bl_levels-1, stored from index 0
  std::vector<double> tau_grad(bl_levels), tau_non_grad(bl_levels), u_sp(bl_levels), rdz_sp(bl_levels),
      rhokm_sp(bl_levels), ngstress_sp(bl_levels), tau_sp(bl_levels), fd_tau_sp(bl_levels);
  double zh_nonloc[1];

  for (int j = 1; j <= total_faces; ++j) {
    int df = face_from_face_selector(j, face_selector_ew[map_w3_2d[0] - 1], face_selector_ns[map_w3_2d[0] - 1]);
    df = std::min(df, nfaces);

    const double fland = surf_interp[map_surf[df - 1] + 0 - 1];
    const double rhokm_land = surf_interp[map_surf[df - 1] + 1 - 1];
    const double rhokm_ssi = surf_interp[map_surf[df - 1] + 2 - 1];
    const double flandfac = surf_interp[map_surf[df - 1] + 3 - 1];
    const double fseafac = surf_interp[map_surf[df - 1] + 4 - 1];
    zh_nonloc[0] = surf_interp[map_surf[df - 1] + 5 - 1];

    for (int k = 0; k <= bl_levels - 1; ++k) {
      u_sp[k] = u_physics[map_half[df - 1] + k - 1];
      rdz_sp[k] = rdz[map_rdz[df - 1] + k - 1];
      rhokm_sp[k] = rhokm[map_full[df - 1] + k - 1];
      ngstress_sp[k] = ngstress[map_full[df - 1] + k - 1];
      fd_tau_sp[k] = fd_tau[map_half[df - 1] + k - 1];
      tau_sp[k] = tau[map_half[df - 1] + k - 1];
    }

    tau_land[map_2d[df - 1] - 1] = rhokm_land * u_sp[0] * flandfac;
    tau_ssi[map_2d[df - 1] - 1] = rhokm_ssi * (u_sp[0] - sea_current[map_curr[df - 1] - 1]) * fseafac;
    tau_sp[0] = fland * tau_land[map_2d[df - 1] - 1] + (1.0 - fland) * tau_ssi[map_2d[df - 1] - 1];

    if (formdrag_dist_drag) {
      if (fland > 0.0) tau_land[map_2d[df - 1] - 1] = tau_land[map_2d[df - 1] - 1] + fd_tau[map_half[df - 1] - 1] / fland;
    }

    // pdims: row_length = 1 here (um_sizes_init(1) before the kernel)
    V2<double> uv{u_sp.data(), 1, 1, 1}, rdzv{rdz_sp.data(), 1, 1, 1 + 1 - 1}, rhokmv{rhokm_sp.data(), 1, 1, 1},
        ngv{ngstress_sp.data(), 1, 1, 1}, fdv{fd_tau_sp.data(), 1, 1, 1}, tauv{tau_sp.data(), 1, 1, 1},
        tgv{tau_grad.data(), 1, 1, 1}, tngv{tau_non_grad.data(), 1, 1, 1};
    // dummy bounds: rdz_u_v and f_ngstress_uv are (.., 2:bl_levels) over rdz_sp(1:), ngstress_sp(1:)
    rdzv = V2<double>{rdz_sp.data() + 1, 1, 1, 2};
    ngv = V2<double>{ngstress_sp.data() + 1, 1, 1, 2};
    ex_flux_uv(1, bl_levels, uv, V1<double>{zh_nonloc, 1}, rdzv, rhokmv, ngv, fdv, tauv, tgv, tngv);

    for (int k = 0; k <= bl_levels - 1; ++k) tau[map_half[df - 1] + k - 1] = tau_sp[k];
  }
}

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  nlsizes_namelist_mod::init_bl_levels(ctx.config);
  bl_option_mod::init(ctx.config);
  jules_surface_mod::init_formdrag(ctx.config);

  const int32_t nfaces = std::atoi(ctx.args[1].expr.c_str());
  const int32_t ndf_half = r.i4s("ndf_as1_tau_w2"), ndf_2d = r.i4s("ndf_as2_tau_land_w2"),
                ndf_full = r.i4s("ndf_as3_rhokm_w2"), ndf_rdz = r.i4s("ndf_as4_rdz_fd1"),
                ndf_surf = r.i4s("ndf_as5_surf_interp_w2"), ndf_curr = r.i4s("ndf_a6_sa_ct_w2_pr"),
                ndf_w3_2d = r.i4s("ndf_a3_fe_sr_ew");
  for (int32_t cell = r.i4s("kcap_loop_start"); cell <= r.i4s("kcap_loop_stop"); ++cell)
    bl_exp_du_code(r.i4s("nlayers_tau_w2"), nfaces, r.r8("tau_w2_data"), r.r8("tau_land_w2_data"),
                   r.r8("tau_ssi_w2_data"), r.r8("rhokm_w2_data"), r.r8("rdz_fd1_data"), r.r8("u_physics_data"),
                   r.r8("surf_interp_w2_data"), r.r8("ngstress_w2_data"), r.r8("fd_tau_w2_data"),
                   r.r8("sea_current_w2_ptr_data"), r.i4("face_selector_ew_data"), r.i4("face_selector_ns_data"),
                   ndf_half, r.i4s("undf_as1_tau_w2"), r.i4("map_as1_tau_w2") + (cell - 1) * ndf_half, ndf_2d,
                   r.i4s("undf_as2_tau_land_w2"), r.i4("map_as2_tau_land_w2") + (cell - 1) * ndf_2d, ndf_full,
                   r.i4s("undf_as3_rhokm_w2"), r.i4("map_as3_rhokm_w2") + (cell - 1) * ndf_full, ndf_rdz,
                   r.i4s("undf_as4_rdz_fd1"), r.i4("map_as4_rdz_fd1") + (cell - 1) * ndf_rdz, ndf_surf,
                   r.i4s("undf_as5_surf_interp_w2"), r.i4("map_as5_surf_interp_w2") + (cell - 1) * ndf_surf,
                   ndf_curr, r.i4s("undf_a6_sa_ct_w2_pr"), r.i4("map_a6_sa_ct_w2_pr") + (cell - 1) * ndf_curr,
                   ndf_w3_2d, r.i4s("undf_a3_fe_sr_ew"), r.i4("map_a3_fe_sr_ew") + (cell - 1) * ndf_w3_2d);
}

}  // namespace

LFRIC_KCAP_KERNEL("bl_exp_du", run);

}  // namespace lfric::physics
