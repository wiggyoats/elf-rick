// bl_hoc_exp_du_kernel_mod (lfric_atm): the explicit surface and boundary-layer stress of the higher-order-closure
// scheme on the W2 faces (or, for l_calc_tau_at_p, on W3), ported bit for bit; mym_ex_flux_uv is translated
// (physics/hoc/gen).
#include <algorithm>
#include <cstdlib>
#include <string>
#include <vector>

#include "science/physics_schemes/hoc/gen/mym_ex_flux_uv.hpp"
#include "science/physics_schemes/hoc/hand/hoc_init.hpp"
#include "jules/modules/jules_surface_mod.hpp"
#include "support/kcap.hpp"
#include "science/physics_schemes/um/modules/atm_fields_bounds_mod.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"
#include "science/physics_schemes/um/modules/sci_face_selector_support_mod.hpp"

namespace lfric::physics {

namespace {

using sci_face_selector_support_mod::face_from_face_selector;

void bl_hoc_exp_du_code(int32_t nfaces, double* tau, double* tau_land, double* tau_ssi, const double* rhokm,
                        const double* rdz, const double* u_physics, const double* surf_interp, const double* rhogam,
                        const double* fd_tau, const double* sea_current, const int32_t* face_selector_ew,
                        const int32_t* face_selector_ns, const int32_t* map_half, const int32_t* map_2d,
                        const int32_t* map_full, const int32_t* map_rdz, const int32_t* map_surf,
                        const int32_t* map_curr, const int32_t* map_w3_2d) {
  const int bl_levels = nlsizes_namelist_mod::bl_levels;
  const bool formdrag_dist_drag = hoc::jules_surface_config_mod::formdrag == hoc::jules_surface_config_mod::formdrag_dist_drag;

  int total_faces;
  if (nfaces == 1) total_faces = 1;
  else total_faces = std::abs(face_selector_ew[map_w3_2d[0] - 1]) + std::abs(face_selector_ns[map_w3_2d[0] - 1]);

  // arrays 0:bl_levels-1, stored from index 0
  std::vector<double> tau_grad(bl_levels), tau_count_grad(bl_levels), u_sp(bl_levels), rdz_sp(bl_levels),
      rhokm_sp(bl_levels), rhogam_sp(bl_levels), tau_sp(bl_levels), fd_tau_sp(bl_levels);

  for (int j = 1; j <= total_faces; ++j) {
    int df = face_from_face_selector(j, face_selector_ew[map_w3_2d[0] - 1], face_selector_ns[map_w3_2d[0] - 1]);
    df = std::min(df, nfaces);  // (works for W3)

    const double fland = surf_interp[map_surf[df - 1] + 0 - 1];
    const double rhokm_land = surf_interp[map_surf[df - 1] + 1 - 1];
    const double rhokm_ssi = surf_interp[map_surf[df - 1] + 2 - 1];
    const double flandfac = surf_interp[map_surf[df - 1] + 3 - 1];
    const double fseafac = surf_interp[map_surf[df - 1] + 4 - 1];

    for (int k = 0; k <= bl_levels - 1; ++k) {
      u_sp[k] = u_physics[map_half[df - 1] + k - 1];
      rdz_sp[k] = rdz[map_rdz[df - 1] + k - 1];
      rhokm_sp[k] = rhokm[map_full[df - 1] + k - 1];
      rhogam_sp[k] = rhogam[map_half[df - 1] + k - 1];
      fd_tau_sp[k] = fd_tau[map_half[df - 1] + k - 1];
      tau_sp[k] = tau[map_half[df - 1] + k - 1];
    }

    tau_land[map_2d[df - 1] - 1] = rhokm_land * u_sp[0] * flandfac;
    tau_ssi[map_2d[df - 1] - 1] = rhokm_ssi * (u_sp[0] - sea_current[map_curr[df - 1] - 1]) * fseafac;
    tau_sp[0] = fland * tau_land[map_2d[df - 1] - 1] + (1.0 - fland) * tau_ssi[map_2d[df - 1] - 1];

    if (formdrag_dist_drag) {
      if (fland > 0.0) tau_land[map_2d[df - 1] - 1] = tau_land[map_2d[df - 1] - 1] + fd_tau[map_half[df - 1] - 1] / fland;
    }

    // (rdz_sp(1) passed: the dummy rdz_u_v(.., 2:bl_levels) starts at rdz_sp(1); rhogam_sp whole as (.., 2:bl_levels))
    hoc::mym_ex_flux_uv(atm_fields_bounds_mod::pdims, atm_fields_bounds_mod::pdims, atm_fields_bounds_mod::pdims,
                        bl_levels, rdz_sp.data() + 1, rhokm_sp.data(), rhogam_sp.data(), u_sp.data(),
                        fd_tau_sp.data(), tau_sp.data(), tau_grad.data(), tau_count_grad.data());

    for (int k = 0; k <= bl_levels - 1; ++k) tau[map_half[df - 1] + k - 1] = tau_sp[k];
  }
}

// The W2 site (bl_hoc_exp_du.1) and the W3 one called for each wind component (bl_hoc_exp_du.2): the record's
// names are taken from the argument list (same order).
void run(kcap::Record& r, const kcap::Context& ctx) {
  nlsizes_namelist_mod::init_bl_levels(ctx.config);
  nlsizes_namelist_mod::init_model_levels(ctx.config);
  hoc::init_hoc(ctx.config);
  jules_surface_mod::init_formdrag(ctx.config);
  atm_fields_bounds_mod::set_bounds_all(1, 1, nlsizes_namelist_mod::model_levels);  // (um_sizes_init(1))
  const auto nm = [&](int i) -> const std::string& { return ctx.args[std::size_t(i)].name; };
  const int32_t nfaces = std::atoi(ctx.args[1].expr.c_str());
  // arguments: 0 nlayers, 1 nfaces, 2 tau, 3 tau_land, 4 tau_ssi, 5 rhokm, 6 rdz, 7 u, 8 surf_interp, 9 rhogam,
  // 10 fd_tau, 11 sea_current, 12/13 face selectors, then (ndf, undf, map) for half, 2d, full, rdz, surf, curr, w3_2d
  const auto map = [&](int t, int32_t cell) { return r.i4(nm(14 + 3 * t + 2)) + (cell - 1) * r.i4s(nm(14 + 3 * t)); };
  for (int32_t cell = r.i4s("kcap_loop_start"); cell <= r.i4s("kcap_loop_stop"); ++cell)
    bl_hoc_exp_du_code(nfaces, r.r8(nm(2)), r.r8(nm(3)), r.r8(nm(4)), r.r8(nm(5)), r.r8(nm(6)), r.r8(nm(7)),
                       r.r8(nm(8)), r.r8(nm(9)), r.r8(nm(10)), r.r8(nm(11)), r.i4(nm(12)), r.i4(nm(13)),
                       map(0, cell), map(1, cell), map(2, cell), map(3, cell), map(4, cell), map(5, cell), map(6, cell));
}

}  // namespace

LFRIC_KCAP_KERNEL("bl_hoc_exp_du", run);

}  // namespace lfric::physics
