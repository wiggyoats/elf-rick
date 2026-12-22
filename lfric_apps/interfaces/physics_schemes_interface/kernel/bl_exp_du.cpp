// bl_exp_du_kernel_mod (lfric_atm), ported bit for bit.
#include "interfaces/physics_schemes_interface/kernel/bl_exp_du.hpp"

#include <algorithm>
#include <cstdlib>
#include <vector>

#include "support/fortran.hpp"
#include "jules/modules/jules_surface_mod.hpp"
#include "support/device_mirror_cache.hpp"
#include "support/kcap.hpp"
#include "science/physics_schemes/um/ex_flux_uv.hpp"
#include "support/farray.hpp"
#include "science/physics_schemes/um/modules/bl_option_mod.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"
#include "science/physics_schemes/um/modules/sci_face_selector_support_mod.hpp"
#ifdef KOKKOS_ENABLE_CUDA
#include "science/physics_schemes/um/bl_du_device_gen.hpp"
#endif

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
  // Two call sites: the W2 version (tau_w2 ...) and the W3 version for each wind component (tauy ...):
  // the argument names differ, the order is the same.
  const bool w2 = r.has("tau_w2_data");
  auto nm = [&](const char* w2name, const char* w3name) { return std::string(w2 ? w2name : w3name); };
  // (the W3 site is called for the x component, then the y component)
  const bool wx = !w2 && r.has("taux_data");
  const std::string c = wx ? "x" : "y";
  const std::string tau = w2 ? "tau_w2" : "tau" + c, tau_land = w2 ? "tau_land_w2" : "tau" + c + "_land",
                    rhokm = w2 ? "rhokm_w2" : "rhokm_bl", rdz = w2 ? "rdz_fd1" : "rdz_wth",
                    surf = w2 ? "surf_interp_w2" : "surf_interp", curr = w2 ? "sa_ct_w2_pr" : (wx ? "sa_u_ct_pr" : "sa_v_ct_pr");
  const int32_t ndf_half = r.i4s("ndf_as1_" + tau), ndf_2d = r.i4s("ndf_as2_" + tau_land),
                ndf_full = r.i4s("ndf_as3_" + rhokm), ndf_rdz = r.i4s("ndf_as4_" + rdz),
                ndf_surf = r.i4s("ndf_as5_" + surf), ndf_curr = r.i4s("ndf_a6_" + curr),
                ndf_w3_2d = r.i4s("ndf_a3_fe_sr_ew");
#ifdef KOKKOS_ENABLE_CUDA
  // On the device the cells run at the same time. The Fortran (and the host loop below) runs them one after the other,
  // uncoloured, because the face selectors give every face to exactly one cell (sci_face_selector_support_mod: a face
  // that a cell has taken is counted and the next cell leaves it out). So the result cannot depend on the order as long
  // as that holds, and it is tested here on the maps of the call: the cells write tau at map_half + (0..bl_levels-1) and
  // tau_land and tau_ssi at map_2d, and of these arrays they read only what they write.
  if (devphys::bl2_enabled()) {
    static devphys::DisjointMemo memo_3d, memo_2d;
    const int32_t start = r.i4s("kcap_loop_start"), ncell = r.i4s("kcap_loop_stop") - start + 1;
    const int bl_levels = nlsizes_namelist_mod::bl_levels;
    const int32_t *map_half = r.i4("map_as1_" + tau), *map_2d = r.i4("map_as2_" + tau_land), *map_w3_2d = r.i4("map_a3_fe_sr_ew");
    const int32_t *ew = r.i4("face_selector_ew_data"), *ns = r.i4("face_selector_ns_data");
    std::vector<std::int64_t> w3d, w2d;
    for (int32_t c = start - 1; c < start - 1 + ncell; ++c) {
      const int32_t k = map_w3_2d[std::size_t(c) * ndf_w3_2d] - 1;
      const int total = nfaces == 1 ? 1 : std::abs(ew[k]) + std::abs(ns[k]);
      for (int j = 1; j <= total; ++j) {
        const int df = std::min(face_from_face_selector(j, ew[k], ns[k]), nfaces);
        w3d.insert(w3d.end(), {map_half[std::size_t(c) * ndf_half + df - 1], bl_levels});
        w2d.insert(w2d.end(), {map_2d[std::size_t(c) * ndf_2d + df - 1], 1});
      }
    }
    if (devphys::ranges_disjoint(w3d, memo_3d) && devphys::ranges_disjoint(w2d, memo_2d)) {
      if (ncell < 1) return;
      devphys::MirrorSet m(r, true);
      bdev_du::BlExpDuCells f;
      const std::size_t c0 = std::size_t(start - 1);
      f.nfaces = nfaces;
      f.tau = m(tau + "_data");
      f.tau_land = m(tau_land + "_data");
      f.tau_ssi = m((w2 ? std::string("tau_ssi_w2") : "tau" + c + "_ssi") + "_data");
      f.rhokm = m(rhokm + "_data");
      f.rdz = m(rdz + "_data");
      f.u_physics = m(nm("u_physics", wx ? "u_in_w3" : "v_in_w3") + "_data");
      f.surf_interp = m(surf + "_data");
      f.ngstress = m(nm("ngstress_w2", "ngstress_bl") + "_data");
      f.fd_tau = m(nm("fd_tau_w2", wx ? "fd_taux" : "fd_tauy") + "_data");
      f.sea_current = m(nm("sea_current_w2_ptr", wx ? "sea_u_current_ptr" : "sea_v_current_ptr") + "_data");
      f.face_selector_ew = m("face_selector_ew_data");
      f.face_selector_ns = m("face_selector_ns_data");
      const auto map = [&](const std::string& name, const int32_t ndf) {
        const int32_t* p = m(name);
        return p + c0 * std::size_t(ndf);
      };
      f.map_half = map("map_as1_" + tau, f.ndf_half = ndf_half);
      f.map_2d = map("map_as2_" + tau_land, f.ndf_2d = ndf_2d);
      f.map_full = map("map_as3_" + rhokm, f.ndf_full = ndf_full);
      f.map_rdz = map("map_as4_" + rdz, f.ndf_rdz = ndf_rdz);
      f.map_surf = map("map_as5_" + surf, f.ndf_surf = ndf_surf);
      f.map_curr = map("map_a6_" + curr, f.ndf_curr = ndf_curr);
      f.map_w3_2d = map("map_a3_fe_sr_ew", f.ndf_w3_2d = ndf_w3_2d);
      bdev_du::upload(Kokkos::DefaultExecutionSpace().cuda_stream(), true, bdev_du::Params{});
      // (nine work arrays of bl_levels in the call tree; there is no refusal in it, so no option to test)
      devphys::launch_columns(f, ncell, std::size_t(160) * bl_levels + 4096, true, 0, "bl_exp_du");
      m.finish();
      return;
    }
  }
#endif
  for (int32_t cell = r.i4s("kcap_loop_start"); cell <= r.i4s("kcap_loop_stop"); ++cell)
    bl_exp_du_code(r.i4s("nlayers_" + tau), nfaces, r.r8(tau + "_data"), r.r8(tau_land + "_data"),
                   r.r8((w2 ? std::string("tau_ssi_w2") : "tau" + c + "_ssi") + "_data"), r.r8(rhokm + "_data"), r.r8(rdz + "_data"),
                   r.r8(nm("u_physics", wx ? "u_in_w3" : "v_in_w3") + "_data"), r.r8(surf + "_data"),
                   r.r8(nm("ngstress_w2", "ngstress_bl") + "_data"), r.r8(nm("fd_tau_w2", wx ? "fd_taux" : "fd_tauy") + "_data"),
                   r.r8(nm("sea_current_w2_ptr", wx ? "sea_u_current_ptr" : "sea_v_current_ptr") + "_data"), r.i4("face_selector_ew_data"),
                   r.i4("face_selector_ns_data"), ndf_half, r.i4s("undf_as1_" + tau),
                   r.i4("map_as1_" + tau) + (cell - 1) * ndf_half, ndf_2d, r.i4s("undf_as2_" + tau_land),
                   r.i4("map_as2_" + tau_land) + (cell - 1) * ndf_2d, ndf_full, r.i4s("undf_as3_" + rhokm),
                   r.i4("map_as3_" + rhokm) + (cell - 1) * ndf_full, ndf_rdz, r.i4s("undf_as4_" + rdz),
                   r.i4("map_as4_" + rdz) + (cell - 1) * ndf_rdz, ndf_surf, r.i4s("undf_as5_" + surf),
                   r.i4("map_as5_" + surf) + (cell - 1) * ndf_surf, ndf_curr, r.i4s("undf_a6_" + curr),
                   r.i4("map_a6_" + curr) + (cell - 1) * ndf_curr, ndf_w3_2d, r.i4s("undf_a3_fe_sr_ew"),
                   r.i4("map_a3_fe_sr_ew") + (cell - 1) * ndf_w3_2d);
}

}  // namespace

LFRIC_KCAP_KERNEL("bl_exp_du", run);
static const devphys::Bl2DeviceRegistrar bl_exp_du_device_registrar("bl_exp_du");  // LFRIC_BL2_DEVICE=1

}  // namespace lfric::physics
