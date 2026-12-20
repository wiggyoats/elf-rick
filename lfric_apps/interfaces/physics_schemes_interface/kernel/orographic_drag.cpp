// orographic_drag_kernel_mod: UM orographic drag, ported from orographic_drag_kernel_mod.f90
#include "interfaces/physics_schemes_interface/kernel/orographic_drag.hpp"

#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <vector>

#include "support/column_chunks.hpp"
#include "support/fortran.hpp"
#include "support/kcap.hpp"
#include "science/physics_schemes/um/gw_block.hpp"
#include "science/physics_schemes/um/gw_setup.hpp"
#include "science/physics_schemes/um/gw_wave.hpp"
#include "science/physics_schemes/um/modules/g_wave_input_mod.hpp"
#include "science/physics_schemes/um/modules/orographic_drag_config_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/timestep_mod.hpp"

namespace lfric::physics {

void orographic_drag_code(int32_t max_pos_cells, int32_t nlayers, double* du_orog_blk, double* dv_orog_blk,
                          double* du_orog_gwd, double* dv_orog_gwd, double* dtemp_orog_blk, double* dtemp_orog_gwd,
                          const double* u_in_w3, const double* v_in_w3, const double* wetrho_in_w3,
                          const double* theta_in_wth, const double* exner_in_wth, const double* sd_orog,
                          const double* grad_xx_orog, const double* grad_xy_orog, const double* grad_yy_orog,
                          const double* mr_v, const double* mr_cl, const double* mr_cf, const double* height_w3,
                          const double* height_wth, double* taux_orog_blk, double* tauy_orog_blk,
                          double* taux_orog_gwd, double* tauy_orog_gwd, int32_t ndf_w3, int32_t /*undf_w3*/,
                          const int32_t* map_w3, int32_t ndf_wth, int32_t /*undf_wth*/, const int32_t* map_wth,
                          int32_t ndf_2d, int32_t /*undf_2d*/, const int32_t* map_2d, int32_t seg_len,
                          const int32_t* cell_index) {
  using namespace orographic_drag_config_mod;
  using planet_constants_mod::kappa;
  using planet_constants_mod::p_zero;
  (void)max_pos_cells;
  const double timestep = timestep_mod::timestep;
  // Fortran 2-D map(ndf, max_pos_cells): map(1, cell_index(i))
  auto mw3 = [&](int i) { return map_w3[std::size_t(cell_index[i - 1] - 1) * ndf_w3]; };
  auto mwth = [&](int i) { return map_wth[std::size_t(cell_index[i - 1] - 1) * ndf_wth]; };
  auto m2d = [&](int i) { return map_2d[std::size_t(cell_index[i - 1] - 1) * ndf_2d]; };

  const std::size_t n2 = std::size_t(seg_len), n3 = n2 * nlayers, nt = n2 * (nlayers + 1);
  auto L = [&](int i, int k) { return std::size_t(i - 1) + std::size_t(k - 1) * seg_len; };  // k = 1..nlayers
  auto T = [&](int i, int k) { return std::size_t(i - 1) + std::size_t(k) * seg_len; };      // k = 0..nlayers

  std::vector<double> u_on_p(n3), v_on_p(n3), theta(n3), temp(n3), press(n3), q(n3), qcl(n3), qcf(n3),
      dtemp_dt_blk(n3), dtemp_dt_orog_gwd(n3), wetrho(n3), du_dt_blk(n3), du_dt_orog_gwd(n3), dv_dt_blk(n3),
      dv_dt_orog_gwd(n3), z_rho_levels(n3), z_theta_levels(n3);
  std::vector<double> tau_x_blk(nt), tau_y_blk(nt), tau_x_orog_gwd(nt), tau_y_orog_gwd(nt);
  constexpr double delta_lambda = 1.0, delta_phi = 1.0;
  constexpr bool nonhydro = false, dynbeta = false;
  std::vector<double> latitude(n2);
  std::vector<double> nsq(n3), nsq_dry(n3), nsq_unsat(n3), nsq_sat(n3), dzcond(n3);
  std::vector<char> l_lapse_c(n3);
  std::vector<double> ulow(n2), vlow(n2), rholow(n2), nlow(n2), psilow(n2), psi1(n2), modu(n2);
  std::vector<double> sd(n2), grad_xx(n2), grad_xy(n2), grad_yy(n2), orog_f1(n2), orog_f2(n2), orog_f3(n2),
      orog_amp(n2);
  std::vector<double> mt_high(n2), slope(n2), anis(n2), banis(n2), canis(n2), mtdir(n2), zb(n2);
  std::vector<int> ktop(n2), kbot(n2);
  std::vector<char> drag_c(n2);
  std::vector<double> u_s_d(n2), v_s_d(n2), nsq_s_d(n2), fr_d(n2), bld_d(n2), bldt_d(n2), tausx_d(n2), tausy_d(n2);
  std::vector<double> du_dt_diag(n3), dv_dt_diag(n3), stress_u(nt), stress_v(nt);
  // std::vector<bool>-free logical storage: bool arrays
  std::unique_ptr<bool[]> l_lapse(new bool[n3]), drag(new bool[n2]);

  for (std::size_t i = 0; i < n2; ++i) latitude[i] = 1.0;
  for (std::size_t i = 0; i < n2; ++i) drag[i] = true;

  // Increments are added onto previous ones in the UM code: start from zero
  for (int i = 1; i <= seg_len; ++i)
    for (int k = 1; k <= nlayers; ++k) {
      du_dt_orog_gwd[L(i, k)] = 0.0;
      dv_dt_orog_gwd[L(i, k)] = 0.0;
      du_dt_blk[L(i, k)] = 0.0;
      dv_dt_blk[L(i, k)] = 0.0;
      dtemp_dt_blk[L(i, k)] = 0.0;
      dtemp_dt_orog_gwd[L(i, k)] = 0.0;
    }

  for (int i = 1; i <= seg_len; ++i)
    for (int k = 1; k <= nlayers; ++k) {
      u_on_p[L(i, k)] = u_in_w3[mw3(i) + k - 1 - 1];
      v_on_p[L(i, k)] = v_in_w3[mw3(i) + k - 1 - 1];
      wetrho[L(i, k)] = wetrho_in_w3[mw3(i) + k - 1 - 1];
      theta[L(i, k)] = theta_in_wth[mwth(i) + k - 1];
      temp[L(i, k)] = exner_in_wth[mwth(i) + k - 1] * theta_in_wth[mwth(i) + k - 1];
      // Pressure on layer boundaries (the top layer is set to zero below)
      press[L(i, k)] = p_zero * frpow(exner_in_wth[mwth(i) + k - 1], 1.0 / kappa);
      q[L(i, k)] = mr_v[mwth(i) + k - 1];
      qcl[L(i, k)] = mr_cl[mwth(i) + k - 1];
      qcf[L(i, k)] = mr_cf[mwth(i) + k - 1];
      l_lapse[L(i, k)] = false;
      z_rho_levels[L(i, k)] = height_w3[mw3(i) + k - 1 - 1] - height_wth[mwth(i) + 0 - 1];
      z_theta_levels[L(i, k)] = height_wth[mwth(i) + k - 1] - height_wth[mwth(i) + 0 - 1];
    }
  for (int i = 1; i <= seg_len; ++i) {
    press[L(i, nlayers)] = 0.0;
    sd[i - 1] = sd_orog[m2d(i) - 1];
    grad_xx[i - 1] = grad_xx_orog[m2d(i) - 1];
    grad_xy[i - 1] = grad_xy_orog[m2d(i) - 1];
    grad_yy[i - 1] = grad_yy_orog[m2d(i) - 1];
    // Scale-aware inputs (not currently used in LFRic)
    orog_f1[i - 1] = 0.0;
    orog_f2[i - 1] = 0.0;
    orog_f3[i - 1] = 0.0;
    orog_amp[i - 1] = 0.0;
  }

  const double fbcd = cd_flow_blocking, gsharp = gwd_scaling, gwd_frc = fr_crit_gwd, gwd_fsat = fr_sat_gwd,
               nsigma = mountain_height_scaling;
  const bool l_fb_heating = orographic_blocking_heating, l_gw_heating = orographic_gwd_heating,
             l_smooth = vertical_smoothing;
  const bool tau_x_blk_flag = taux_orog_blk != nullptr, tau_y_blk_flag = tauy_orog_blk != nullptr,
             tau_x_orog_gwd_flag = taux_orog_gwd != nullptr, tau_y_orog_gwd_flag = tauy_orog_gwd != nullptr;
  const bool off = false;

  gw_setup(nlayers, seg_len, seg_len, u_on_p.data(), v_on_p.data(), wetrho.data(), theta.data(), temp.data(),
           q.data(), qcl.data(), qcf.data(), press.data(), nsq.data(), nsq_dry.data(), nsq_unsat.data(),
           nsq_sat.data(), dzcond.data(), l_lapse.get(), kbot.data(), ulow.data(), vlow.data(), rholow.data(),
           nlow.data(), psilow.data(), psi1.data(), modu.data(), z_theta_levels.data(), sd.data(), grad_xx.data(),
           grad_xy.data(), grad_yy.data(), mt_high.data(), slope.data(), anis.data(), banis.data(), canis.data(),
           mtdir.data(), ktop.data(), drag.get(), nsigma, u_s_d.data(), off, seg_len, v_s_d.data(), off, seg_len);

  gw_block(nlayers, seg_len, seg_len, timestep, u_on_p.data(), v_on_p.data(), wetrho.data(), nsq.data(),
           ulow.data(), vlow.data(), modu.data(), z_rho_levels.data(), z_theta_levels.data(), mt_high.data(),
           sd.data(), slope.data(), anis.data(), mtdir.data(), zb.data(), banis.data(), canis.data(),
           du_dt_blk.data(), dv_dt_blk.data(), dtemp_dt_blk.data(), fbcd, gwd_frc, drag.get(), l_fb_heating,
           du_dt_diag.data(), seg_len, off, dv_dt_diag.data(), seg_len, off, stress_u.data(), off, seg_len, off,
           stress_v.data(), off, seg_len, tau_x_blk.data(), seg_len, tau_x_blk_flag, tau_y_blk.data(), seg_len,
           tau_y_blk_flag, fr_d.data(), off, seg_len, bld_d.data(), off, seg_len, bldt_d.data(), off, seg_len,
           tausx_d.data(), off, seg_len, tausy_d.data(), off, seg_len);

  gw_wave(nlayers, seg_len, seg_len, u_on_p.data(), v_on_p.data(), wetrho.data(), nsq_dry.data(), nsq_unsat.data(),
          nsq_sat.data(), dzcond.data(), l_lapse.get(), kbot.data(), ulow.data(), vlow.data(), rholow.data(),
          psi1.data(), psilow.data(), nlow.data(), modu.data(), ktop.data(), z_rho_levels.data(),
          z_theta_levels.data(), delta_lambda, delta_phi, latitude.data(), mt_high.data(), sd.data(), slope.data(),
          zb.data(), banis.data(), canis.data(), orog_f1.data(), orog_f2.data(), orog_f3.data(), orog_amp.data(),
          du_dt_orog_gwd.data(), dv_dt_orog_gwd.data(), dtemp_dt_orog_gwd.data(), dynbeta, nonhydro, l_smooth,
          gwd_fsat, gsharp, drag.get(), l_gw_heating, du_dt_diag.data(), seg_len, off, off, dv_dt_diag.data(),
          seg_len, off, stress_u.data(), seg_len, off, off, stress_v.data(), seg_len, off, tau_x_orog_gwd.data(),
          seg_len, tau_x_orog_gwd_flag, tau_y_orog_gwd.data(), seg_len, tau_y_orog_gwd_flag, tausx_d.data(), off,
          seg_len, tausy_d.data(), off, seg_len, nsq_s_d.data(), off, seg_len);

  // Map variables back
  for (int i = 1; i <= seg_len; ++i)
    for (int k = 1; k <= nlayers; ++k) {
      du_orog_blk[mw3(i) + k - 1 - 1] = du_dt_blk[L(i, k)] * timestep;
      dv_orog_blk[mw3(i) + k - 1 - 1] = dv_dt_blk[L(i, k)] * timestep;
      du_orog_gwd[mw3(i) + k - 1 - 1] = du_dt_orog_gwd[L(i, k)] * timestep;
      dv_orog_gwd[mw3(i) + k - 1 - 1] = dv_dt_orog_gwd[L(i, k)] * timestep;
      dtemp_orog_blk[mwth(i) + k - 1] = dtemp_dt_blk[L(i, k)] * timestep;
      dtemp_orog_gwd[mwth(i) + k - 1] = dtemp_dt_orog_gwd[L(i, k)] * timestep;
    }
  // Level 0 increment such that the theta increment equals level 1
  for (int i = 1; i <= seg_len; ++i) {
    dtemp_orog_blk[mwth(i) + 0 - 1] = (dtemp_dt_blk[L(i, 1)] * timestep) * exner_in_wth[mwth(i) + 0 - 1] /
                                      exner_in_wth[mwth(i) + 1 - 1];
    dtemp_orog_gwd[mwth(i) + 0 - 1] = (dtemp_dt_orog_gwd[L(i, 1)] * timestep) * exner_in_wth[mwth(i) + 0 - 1] /
                                      exner_in_wth[mwth(i) + 1 - 1];
    auto put = [&](double* tau, const std::vector<double>& f) {
      if (!tau) return;
      for (int k = 0; k <= nlayers; ++k) tau[mwth(i) + k - 1] = f[T(i, k)];
    };
    put(taux_orog_blk, tau_x_blk);
    put(tauy_orog_blk, tau_y_blk);
    put(taux_orog_gwd, tau_x_orog_gwd);
    put(tauy_orog_gwd, tau_y_orog_gwd);
  }
}

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  const lfric::NamelistFile& nml = ctx.config;
  planet_constants_mod::init(nml);
  timestep_mod::init(nml);
  g_wave_input_mod::init_orographic(nml);
  orographic_drag_config_mod::init(nml);
  auto tau = [&](const char* name) -> double* { return r.get(name).count() == 1 ? nullptr : r.r8(name); };
  // A call is seg_len columns, cell_index(1:seg_len). The model's orographic_drag_alg calls the kernel on segments
  // of gw_segment columns with orography (the last one shorter); Store::orographic_drag passes all those columns in
  // one record, with cell_index listing them and seg_len the segments' length, and they run here as separate
  // calls, in parallel: each writes only its own columns' dofs, and the gravity-wave routines keep no state
  // between calls. (A captured call has cell_index of exactly seg_len columns.)
  const int32_t seg_target = r.i4s("seg_len");
  const int applicable = int(r.get("cell_index").count());
  const int ncall = (applicable + seg_target - 1) / seg_target;
  const int32_t* cells = r.i4("cell_index");
  const int32_t loop_upper_bound = r.i4s("loop_upper_bound"), nlayers = r.i4s("nlayers");
  double *du_blk = r.r8("du_blk"), *dv_blk = r.r8("dv_blk"), *du_gwd = r.r8("du_orog_gwd"), *dv_gwd = r.r8("dv_orog_gwd"),
         *dt_blk = r.r8("dtemp_blk"), *dt_gwd = r.r8("dtemp_orog_gwd");
  const double *u = r.r8("u_in_w3"), *v = r.r8("v_in_w3"), *wetrho = r.r8("wetrho_in_w3"), *theta = r.r8("theta_in_wth"),
               *exner = r.r8("exner_in_w3"), *sd = r.r8("sd_orog"), *gxx = r.r8("grad_xx_orog"),
               *gxy = r.r8("grad_xy_orog"), *gyy = r.r8("grad_yy_orog"), *mv = r.r8("mr_v"), *mcl = r.r8("mr_cl"),
               *mci = r.r8("mr_ci"), *hw3 = r.r8("height_w3"), *hwth = r.r8("height_wth");
  double *txb = tau("taux_blk"), *tyb = tau("tauy_blk"), *txg = tau("taux_gwd"), *tyg = tau("tauy_gwd");
  if (ncall > 1 && (txb || tyb || txg || tyg))
    throw std::runtime_error("orographic_drag: several calls in one record with the stress diagnostics on");
  const int32_t ndf_w3 = r.i4s("ndf_w3"), undf_w3 = r.i4s("undf_w3"), ndf_wth = r.i4s("ndf_wtheta"),
                undf_wth = r.i4s("undf_wtheta"), ndf_2d = r.i4s("ndf_adspc1_sd_orog"),
                undf_2d = r.i4s("undf_adspc1_sd_orog");
  const int32_t *map_w3 = r.i4("map_w3"), *map_wth = r.i4("map_wtheta"), *map_2d = r.i4("map_adspc1_sd_orog");
  auto one_call = [&](const int c) {
    orographic_drag_code(loop_upper_bound, nlayers, du_blk, dv_blk, du_gwd, dv_gwd, dt_blk, dt_gwd, u, v, wetrho,
                         theta, exner, sd, gxx, gxy, gyy, mv, mcl, mci, hw3, hwth, txb, tyb, txg, tyg, ndf_w3,
                         undf_w3, map_w3, ndf_wth, undf_wth, map_wth, ndf_2d, undf_2d, map_2d,
                         std::min(seg_target, applicable - c * seg_target), cells + std::size_t(c) * seg_target);
  };
  if (ncall <= 1)
    one_call(0);
  else
    host_parallel_for("orographic_drag_columns", 0, ncall, one_call);
}

}  // namespace

LFRIC_KCAP_KERNEL("orographic_drag", run);

}  // namespace lfric::physics
