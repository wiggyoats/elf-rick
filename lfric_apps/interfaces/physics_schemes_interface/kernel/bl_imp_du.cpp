// bl_imp_du_kernel_mod (lfric_atm), ported bit for bit.
#include "interfaces/physics_schemes_interface/kernel/bl_imp_du.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <stdexcept>
#include <vector>

#include "support/fortran.hpp"
#include "support/device_mirror_cache.hpp"
#include "support/kcap.hpp"
#include "science/physics_schemes/um/modules/bl_option_mod.hpp"
#include "science/physics_schemes/um/modules/extrusion_config_mod.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"
#include "science/physics_schemes/um/modules/sci_face_selector_support_mod.hpp"
#ifdef KOKKOS_ENABLE_CUDA
#include "science/physics_schemes/um/bl_du_device_gen.hpp"
#endif

namespace lfric::physics {

namespace {

// Config values the kernel reads (blayer, timestepping namelists).
bool g_fric_heating = false;
bool g_bl_mix_w = false;
int g_outer_iterations = 0;

// Arrays 0:bl_levels-1 are std::vector<double> indexed from 0.
// matrix_sweep of the Fortran module.
void matrix_sweep(std::vector<double>& du_bl_sp, double& du_1, std::vector<double>& cq_cm, double& cq_cm_1, int df,
                  double gamma1, double gamma2, const double* height_w1, const std::vector<double>& dtrdz,
                  const std::vector<double>& tau, const std::vector<double>& du_nt,
                  const std::vector<double>& rhokm_sp, const std::vector<double>& rdz_sp, int k_blend,
                  const int32_t* map_w1) {
  const int bl_levels = nlsizes_namelist_mod::bl_levels;
  const double planet_radius = extrusion_config_mod::planet_radius;
  auto H = [&](int k) { return height_w1[map_w1[df - 1] + k - 1]; };
  double r_sq, rr_sq, rbm, am, cu_prod;

  // Topmost level
  int k = bl_levels - 1;
  r_sq = fipow(H(k) + planet_radius, 2);
  du_bl_sp[k] = -dtrdz[k] * r_sq * tau[k];
  du_bl_sp[k] = gamma2 * (du_bl_sp[k] + du_nt[k]);

  cq_cm[k] = -dtrdz[k] * gamma1 * r_sq * rhokm_sp[k] * rdz_sp[k];

  rbm = 1.0 / (1.0 - cq_cm[k]);
  du_bl_sp[k] = rbm * du_bl_sp[k];
  cq_cm[k] = rbm * cq_cm[k];

  // Downward sweep
  for (k = bl_levels - 2; k >= 1; --k) {
    r_sq = fipow(H(k) + planet_radius, 2);
    rr_sq = fipow(H(k + 1) + planet_radius, 2);

    du_bl_sp[k] = dtrdz[k] * (rr_sq * tau[k + 1] - r_sq * tau[k]);
    du_bl_sp[k] = gamma2 * (du_bl_sp[k] + du_nt[k]);

    am = -dtrdz[k] * gamma1 * rr_sq * rhokm_sp[k + 1] * rdz_sp[k + 1];

    cq_cm[k] = -dtrdz[k] * gamma1 * r_sq * rhokm_sp[k] * rdz_sp[k];

    rbm = 1.0 / (1.0 - cq_cm[k] - am * (1.0 + cq_cm[k + 1]));

    du_bl_sp[k] = du_bl_sp[k] - am * du_bl_sp[k + 1];

    du_bl_sp[k] = rbm * du_bl_sp[k];
    cq_cm[k] = rbm * cq_cm[k];
  }

  // Surface level
  k = 0;
  r_sq = fipow(H(k) + planet_radius, 2);
  rr_sq = fipow(H(k + 1) + planet_radius, 2);

  du_bl_sp[k] = dtrdz[k] * rr_sq * tau[k + 1];
  du_bl_sp[k] = gamma2 * (du_bl_sp[k] + du_nt[k]);

  am = -dtrdz[k] * gamma1 * rr_sq * rhokm_sp[k + 1] * rdz_sp[k + 1];

  rbm = 1.0 / (1.0 - am * (1.0 + cq_cm[k + 1]));

  du_bl_sp[k] = du_bl_sp[k] - am * du_bl_sp[k + 1];

  du_bl_sp[k] = rbm * du_bl_sp[k];
  cq_cm[k] = rbm * r_sq * dtrdz[k];

  // Upward sweep of matrix (to k_blend)
  k = k_blend;
  du_1 = du_bl_sp[k];
  cu_prod = cq_cm[k];
  for (k = k_blend - 1; k >= 0; --k) {
    du_1 = du_1 + ((k_blend % 2 == 0) ? 1 : -1) * du_bl_sp[k] * cu_prod;
    cu_prod = cu_prod * cq_cm[k];
  }
  k = 0;
  cq_cm_1 = (((k_blend + k) % 2 == 0) ? 1 : -1) * cu_prod;
}

}  // namespace

void bl_imp_du_code(int32_t nlayers, int32_t outer, double* du_bl, double* dissip, double* tau, double* wind10m,
                    double* wind10m_neut, const double* tau_land, double* tau_ssi, double* pseudotau,
                    const double* rhokm, const double* rdz, const double* dtrdz, const double* wetrho,
                    const double* u_physics, const double* u_phys_latest, const double* surf_interp,
                    const double* dw_bl, const double* dA, const double* height_w1, const double* height_w2,
                    const int32_t* face_selector_ew, const int32_t* face_selector_ns, int32_t, int32_t,
                    const int32_t* map_w2, int32_t, int32_t, const int32_t* map_w2_2d, int32_t, int32_t,
                    const int32_t* map_w1, int32_t, int32_t, const int32_t* map_w2_surf, int32_t, int32_t,
                    const int32_t* map_wth, int32_t, int32_t, const int32_t* map_w3_2d) {
  using namespace bl_option_mod;
  using sci_face_selector_support_mod::face_from_face_selector;
  const int bl_levels = nlsizes_namelist_mod::bl_levels;
  const double sqrt2 = std::sqrt(2.0);

  // Fortran f(i) is f[i - 1].
  const int fs_ew = face_selector_ew[map_w3_2d[0] - 1], fs_ns = face_selector_ns[map_w3_2d[0] - 1];
  std::vector<double> tau_star(bl_levels), cq_cm(bl_levels), du_star(bl_levels), du_nt(bl_levels),
      tau_loc(bl_levels), dtr_rhodz(bl_levels), rhokm_sp(bl_levels), du_bl_sp(bl_levels), rdz_sp(bl_levels);
  double du_1, cq_cm_1, tau_land_star, tau_ssi_star;

  for (int j = 1; j <= std::abs(fs_ew) + std::abs(fs_ns); ++j) {
    const int df = face_from_face_selector(j, fs_ew, fs_ns);
    const int w2 = map_w2[df - 1], w22 = map_w2_2d[df - 1], w2s = map_w2_surf[df - 1];

    const double fland = surf_interp[w2s + 0 - 1];
    const double fb_surf = surf_interp[w2s + 6 - 1];
    const int k_blend = int(surf_interp[w2s + 7 - 1]);
    const double cdr10m = surf_interp[w2s + 8 - 1];
    const double cd10m_neut = surf_interp[w2s + 9 - 1];
    const double cdr10m_neut = surf_interp[w2s + 10 - 1];

    double pnonl;
    if (fb_surf > 0.0) pnonl = puns;
    else pnonl = pstb;

    // Set implicit weights for predictor section
    const double i1 = (1.0 + 1.0 / sqrt2) * (1.0 + pnonl);
    const double e1 = (1.0 + 1.0 / sqrt2) * (pnonl + 1.0 / sqrt2 + std::sqrt(pnonl * (sqrt2 - 1.0) + 0.5));
    const double e2 = (1.0 + 1.0 / sqrt2) * (pnonl + 1.0 / sqrt2 - std::sqrt(pnonl * (sqrt2 - 1.0) + 0.5));
    const double gamma1 = i1;
    double gamma2 = i1 - e1;

    // Take local copies so we don't over-write input values on each outer iteration
    for (int k = 0; k <= bl_levels - 1; ++k) tau_loc[k] = tau[w2 + k - 1];
    double tau_ssi_loc = tau_ssi[w22 - 1];
    double tau_land_loc = tau_land[w22 - 1];

    // bdy_impl3 - predictor section
    for (int k = 0; k <= bl_levels - 1; ++k) {
      du_nt[k] = u_phys_latest[w2 + k - 1] - u_physics[w2 + k - 1];
      dtr_rhodz[k] = dtrdz[w2 + k - 1] / wetrho[w2 + k - 1];
      rhokm_sp[k] = rhokm[w2 + k - 1];
      du_bl_sp[k] = du_bl[w2 + k - 1];
      rdz_sp[k] = rdz[map_w1[df - 1] + k - 1];
    }

    matrix_sweep(du_bl_sp, du_1, cq_cm, cq_cm_1, df, gamma1, gamma2, height_w1, dtr_rhodz, tau_loc, du_nt, rhokm_sp,
                 rdz_sp, k_blend, map_w1);

    // Jules im_sf_pt2 - predictor section
    if (fland > 0.0) {
      tau_land_star = (gamma2 * tau_land_loc + gamma1 * rhokm_sp[0] * du_1) / (1.0 + gamma1 * rhokm_sp[0] * cq_cm_1);
    } else {
      tau_land_star = 0.0;
    }
    if (fland < 1.0) {
      tau_ssi_star = (gamma2 * tau_ssi_loc + gamma1 * rhokm_sp[0] * du_1) / (1.0 + gamma1 * rhokm_sp[0] * cq_cm_1);
    } else {
      tau_ssi_star = 0.0;
    }
    tau_star[0] = fland * tau_land_star + (1.0 - fland) * tau_ssi_star;

    // bdy_impl4 - predictor section
    du_bl_sp[0] = du_bl_sp[0] - cq_cm[0] * tau_star[0];

    for (int k = 1; k <= bl_levels - 1; ++k) {
      du_bl_sp[k] = du_bl_sp[k] - cq_cm[k] * du_bl_sp[k - 1];
      tau_star[k] = gamma2 * tau_loc[k] + gamma1 * rhokm_sp[k] * rdz_sp[k] * (du_bl_sp[k] - du_bl_sp[k - 1]);
    }

    for (int k = 0; k <= bl_levels - 1; ++k) du_star[k] = du_bl_sp[k];

    // bdy_impl3 - corrector section
    gamma2 = i1 - e2;

    for (int k = 1; k <= bl_levels - 1; ++k)
      tau_loc[k] = tau_loc[k] + rhokm_sp[k] * (du_bl_sp[k] - du_bl_sp[k - 1]) * rdz_sp[k];

    matrix_sweep(du_bl_sp, du_1, cq_cm, cq_cm_1, df, gamma1, gamma2, height_w1, dtr_rhodz, tau_loc, du_nt, rhokm_sp,
                 rdz_sp, k_blend, map_w1);

    // Jules im_sf_pt2 - corrector section
    if (fland > 0.0) {
      tau_land_loc = (gamma2 * (tau_land_loc + rhokm_sp[0] * du_star[0]) + gamma1 * rhokm_sp[0] * du_1) /
                     (1.0 + gamma1 * rhokm_sp[0] * cq_cm_1);
    } else {
      tau_land_loc = 0.0;
    }
    if (fland < 1.0) {
      tau_ssi_loc = (gamma2 * (tau_ssi_loc + rhokm_sp[0] * du_star[0]) + gamma1 * rhokm_sp[0] * du_1) /
                    (1.0 + gamma1 * rhokm_sp[0] * cq_cm_1);
    } else {
      tau_ssi_loc = 0.0;
    }
    tau_loc[0] = fland * tau_land_loc + (1.0 - fland) * tau_ssi_loc;

    // bdy_impl4 - corrector section
    du_bl_sp[0] = du_bl_sp[0] - cq_cm[0] * tau_loc[0];
    tau_loc[0] = tau_loc[0] + tau_star[0];

    for (int k = 1; k <= bl_levels - 1; ++k) du_bl_sp[k] = du_bl_sp[k] - cq_cm[k] * du_bl_sp[k - 1];

    for (int k = 0; k <= bl_levels - 1; ++k) du_bl_sp[k] = du_bl_sp[k] + du_star[k];

    // molecular dissipation rate for frictional heating: first tau
    for (int k = 1; k <= bl_levels - 1; ++k)
      tau_loc[k] = tau_star[k] + gamma2 * tau_loc[k] + gamma1 * rhokm_sp[k] * rdz_sp[k] * (du_bl_sp[k] - du_bl_sp[k - 1]);

    // imp_solver - end
    if (g_fric_heating) {
      for (int k = 0; k <= bl_levels - 2; ++k) {
        dissip[w2 + k - 1] = tau_loc[k + 1] * rdz_sp[k + 1] *
                             (u_physics[w2 + k + 1 - 1] + du_bl_sp[k + 1] - u_physics[w2 + k - 1] - du_bl_sp[k]);
      }
      dissip[w2 - 1] = (tau_loc[0] * (u_physics[w2 - 1] + du_bl_sp[0]) +
                        dissip[w2 - 1] * (height_w2[w2 + 1 - 1] - height_w2[w2 - 1])) /
                       (height_w2[w2 + 1 - 1] - height_w1[map_w1[df - 1] - 1]);
      dissip[w2 + bl_levels - 1 - 1] = 0.0;
    }

    // Diagnostic calculations at final iteration only
    if (outer == g_outer_iterations) {
      tau_ssi[w22 - 1] = (tau_ssi_loc + tau_ssi_star) * dA[w2 - 1];
      tau_land_loc = (tau_land_loc + tau_land_star) * dA[w2 - 1];
      wind10m[w22 - 1] = (u_physics[w2 - 1] + du_bl_sp[0]) * cdr10m * dA[w2 - 1];
      wind10m_neut[w22 - 1] = (u_physics[w2 - 1] + du_bl_sp[0]) * cdr10m_neut * dA[w2 - 1];
      tau[w2 - 1] = fland * tau_land_loc + (1.0 - fland) * tau_ssi[w22 - 1];
      for (int k = 1; k <= bl_levels - 1; ++k) tau[w2 + k - 1] = tau_loc[k] * dA[w2 - 1];
      pseudotau[w22 - 1] = tau[w2 - 1] / cd10m_neut;
    }

    // final increment calculation
    for (int k = 0; k <= bl_levels - 1; ++k)
      du_bl[w2 + k - 1] = du_bl_sp[k] - (u_phys_latest[w2 + k - 1] - u_physics[w2 + k - 1]);

    // Above BL levels there's no increment
    for (int k = bl_levels; k <= nlayers - 1; ++k) du_bl[w2 + k - 1] = 0.0;
  }
  if (g_bl_mix_w) {
    // ((Kprof and bl_mix_w) or (HoC and smagorinsky)) copy the dw_bl increment into du_bl's vertical faces
    for (int k = 1; k <= bl_levels; ++k) du_bl[map_w2[4] - 1 + k] = dw_bl[map_wth[0] - 1 + k];
  }
}

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  nlsizes_namelist_mod::init_bl_levels(ctx.config);
  bl_option_mod::init(ctx.config);
  extrusion_config_mod::init_planet_radius(ctx.config);
  // dw_bl is copied into du_bl's vertical faces for (Kprof and bl_mix_w) or (HoC and smagorinsky)
  const std::string bls = ctx.config.get_string("blayer", "bl_scheme");
  g_bl_mix_w = (bls == "Kprof" && ctx.config.get_logical("blayer", "bl_mix_w", false)) ||
               (bls == "HoC" && ctx.config.get_logical("mixing", "smagorinsky", false));
  g_fric_heating = ctx.config.get_logical("blayer", "fric_heating");
  g_outer_iterations = ctx.config.get_int("timestepping", "outer_iterations");

  const int32_t ndf_w2 = r.i4s("ndf_ads2_du_bl"), ndf_w2_2d = r.i4s("ndf_as1_wind10m_w2"), ndf_w1 = r.i4s("ndf_w1"),
                ndf_surf = r.i4s("ndf_as2_surf_interp_w2"), ndf_wth = r.i4s("ndf_wtheta"),
                ndf_w3_2d = r.i4s("ndf_a3_fe_sr_ew");
#ifdef KOKKOS_ENABLE_CUDA
  // On the device the cells run at the same time: see bl_exp_du.cpp. The cells write du_bl, dissip and tau in the columns of
  // their faces (map_w2, up to nlayers levels), the vertical faces of du_bl (map_w2(5) + 1..bl_levels, with bl_mix_w) and
  // tau_ssi, wind10m, wind10m_neut and pseudotau at map_w2_2d, and of these arrays they read only what they write.
  if (devphys::bl2_enabled()) {
    using sci_face_selector_support_mod::face_from_face_selector;
    static devphys::DisjointMemo memo_3d, memo_2d;
    const int32_t start = r.i4s("kcap_loop_start"), ncell = r.i4s("kcap_loop_stop") - start + 1;
    const int32_t nlayers = r.i4s("nlayers_du_bl");
    const int bl_levels = nlsizes_namelist_mod::bl_levels;
    const int32_t *map_w2 = r.i4("map_ads2_du_bl"), *map_w2_2d = r.i4("map_as1_wind10m_w2"), *map_w3_2d = r.i4("map_a3_fe_sr_ew");
    const int32_t *ew = r.i4("face_selector_ew_data"), *ns = r.i4("face_selector_ns_data");
    std::vector<std::int64_t> w3d, w2d;
    for (int32_t c = start - 1; c < start - 1 + ncell; ++c) {
      const int32_t k = map_w3_2d[std::size_t(c) * ndf_w3_2d] - 1;
      for (int j = 1; j <= std::abs(ew[k]) + std::abs(ns[k]); ++j) {
        const int df = face_from_face_selector(j, ew[k], ns[k]);
        w3d.insert(w3d.end(), {map_w2[std::size_t(c) * ndf_w2 + df - 1], std::max<std::int64_t>(nlayers, bl_levels)});
        w2d.insert(w2d.end(), {map_w2_2d[std::size_t(c) * ndf_w2_2d + df - 1], 1});
      }
      if (g_bl_mix_w) w3d.insert(w3d.end(), {map_w2[std::size_t(c) * ndf_w2 + 4] + 1, bl_levels});
    }
    if (devphys::ranges_disjoint(w3d, memo_3d) && devphys::ranges_disjoint(w2d, memo_2d)) {
      if (ncell < 1) return;
      devphys::MirrorSet m(r, true);
      bdev_du::BlImpDuCells f;
      const std::size_t c0 = std::size_t(start - 1);
      f.nlayers = nlayers;
      f.outer = r.i4s("outer");
      f.du_bl = m("du_bl_data");
      f.dissip = m("dissip_data");
      f.tau = m("tau_w2_data");
      f.wind10m = m("wind10m_w2_data");
      f.wind10m_neut = m("wind10m_neut_w2_data");
      f.tau_land = m("tau_land_w2_data");
      f.tau_ssi = m("tau_ssi_w2_data");
      f.pseudotau = m("pseudotau_w2_data");
      f.rhokm = m("rhokm_w2_data");
      f.rdz = m("rdz_data");
      f.dtrdz = m("dtrdz_data");
      f.wetrho = m("wetrho_in_w2_data");
      f.u_physics = m("u_physics_data");
      f.u_phys_latest = m("u_physics_star_data");
      f.surf_interp = m("surf_interp_w2_data");
      f.dw_bl = m("dw_bl_data");
      f.dA = m("da_data");
      f.height_w1 = m("height_w1_data");
      f.height_w2 = m("height_w2_data");
      f.face_selector_ew = m("face_selector_ew_data");
      f.face_selector_ns = m("face_selector_ns_data");
      const auto map = [&](const std::string& name, const int32_t ndf) {
        const int32_t* p = m(name);
        return p + c0 * std::size_t(ndf);
      };
      f.map_w2 = map("map_ads2_du_bl", f.ndf_w2 = ndf_w2);
      f.map_w2_2d = map("map_as1_wind10m_w2", f.ndf_w2_2d = ndf_w2_2d);
      f.map_w1 = map("map_w1", f.ndf_w1 = ndf_w1);
      f.map_w2_surf = map("map_as2_surf_interp_w2", f.ndf_w2_surf = ndf_surf);
      f.map_wth = map("map_wtheta", f.ndf_wth = ndf_wth);
      f.map_w3_2d = map("map_a3_fe_sr_ew", f.ndf_w3_2d = ndf_w3_2d);
      bdev_du::Params prm{};
      prm.fric_heating = g_fric_heating;
      prm.bl_mix_w = g_bl_mix_w;
      prm.outer_iterations = g_outer_iterations;
      bdev_du::upload(Kokkos::DefaultExecutionSpace().cuda_stream(), true, prm);
      // (nine work arrays of bl_levels; there is no refusal in the call tree, so no option to test)
      devphys::launch_columns(f, ncell, std::size_t(160) * bl_levels + 4096, true, 0, "bl_imp_du");
      m.finish();
      return;
    }
  }
#endif
  for (int32_t cell = r.i4s("kcap_loop_start"); cell <= r.i4s("kcap_loop_stop"); ++cell)
    bl_imp_du_code(r.i4s("nlayers_du_bl"), r.i4s("outer"), r.r8("du_bl_data"), r.r8("dissip_data"),
                   r.r8("tau_w2_data"), r.r8("wind10m_w2_data"), r.r8("wind10m_neut_w2_data"),
                   r.r8("tau_land_w2_data"), r.r8("tau_ssi_w2_data"), r.r8("pseudotau_w2_data"),
                   r.r8("rhokm_w2_data"), r.r8("rdz_data"), r.r8("dtrdz_data"), r.r8("wetrho_in_w2_data"),
                   r.r8("u_physics_data"), r.r8("u_physics_star_data"), r.r8("surf_interp_w2_data"),
                   r.r8("dw_bl_data"), r.r8("da_data"), r.r8("height_w1_data"), r.r8("height_w2_data"),
                   r.i4("face_selector_ew_data"), r.i4("face_selector_ns_data"), ndf_w2, r.i4s("undf_ads2_du_bl"),
                   r.i4("map_ads2_du_bl") + (cell - 1) * ndf_w2, ndf_w2_2d, r.i4s("undf_as1_wind10m_w2"),
                   r.i4("map_as1_wind10m_w2") + (cell - 1) * ndf_w2_2d, ndf_w1, r.i4s("undf_w1"),
                   r.i4("map_w1") + (cell - 1) * ndf_w1, ndf_surf, r.i4s("undf_as2_surf_interp_w2"),
                   r.i4("map_as2_surf_interp_w2") + (cell - 1) * ndf_surf, ndf_wth, r.i4s("undf_wtheta"),
                   r.i4("map_wtheta") + (cell - 1) * ndf_wth, ndf_w3_2d, r.i4s("undf_a3_fe_sr_ew"),
                   r.i4("map_a3_fe_sr_ew") + (cell - 1) * ndf_w3_2d);
}

}  // namespace

LFRIC_KCAP_KERNEL("bl_imp_du", run);
static const devphys::Bl2DeviceRegistrar bl_imp_du_device_registrar("bl_imp_du");  // LFRIC_BL2_DEVICE=1

}  // namespace lfric::physics
