// gw_block (UM gravity_wave_drag/gw_block.f90)
#include "science/physics_schemes/um/gw_block.hpp"

#include <cmath>
#include <vector>

#include "support/fortran.hpp"
#include "science/physics_schemes/um/modules/c_gwave_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"

namespace lfric::physics {

void gw_block(int levels, int points, int gw_seg_size, double dt, const double* u_, const double* v_,
              const double* rho_, const double* nsq_, const double* ulow, const double* vlow,
              const double* modulow, const double* rho_levels_, const double* theta_levels_, const double* mt_high,
              const double* sd_orog, const double* slope, const double* anis, const double* mtdir, double* zb,
              const double* banis, const double* canis, double* dudt_, double* dvdt_, double* dtdt_, double fbcd,
              double fcrit, const bool* l_drag, bool l_fb_heating, double* du_dt_wake, int /*points_du_dt_wake*/,
              bool du_dt_wake_on, double* dv_dt_wake, int /*points_dv_dt_wake*/, bool dv_dt_wake_on,
              double* stress_ud, bool stress_ud_on, int /*points_stress_ud*/, bool stress_ud_p_on, double* stress_vd,
              bool stress_vd_on, int /*points_stress_vd*/, double* stress_ud_wake, int points_stress_ud_wake,
              bool stress_ud_wake_on, double* stress_vd_wake, int points_stress_vd_wake, bool stress_vd_wake_on,
              double* fr_d, bool fr_d_on, int /*points_fr_d*/, double* bld_d, bool bld_d_on, int /*points_bld_d*/,
              double* bldt_d, bool bldt_d_on, int /*points_bldt_d*/, double* tausx_d, bool tausx_d_on,
              int /*points_tausx_d*/, double* tausy_d, bool tausy_d_on, int /*points_tausy_d*/) {
  using c_gwave_mod::lambdaz_max;
  using c_gwave_mod::lambdaz_min;
  using c_gwave_mod::nsq_neutral;
  using c_gwave_mod::zav_converge;
  using c_gwave_mod::zav_iterate;
  using planet_constants_mod::cp;

  auto ix = [&](int i, int k) { return std::size_t(i - 1) + std::size_t(k - 1) * gw_seg_size; };  // (gw_seg_size, levels)
  auto ix0 = [&](int i, int k) { return std::size_t(i - 1) + std::size_t(k) * points; };          // (points, 0:levels)
  auto u = [&](int i, int k) { return u_[ix(i, k)]; };
  auto v = [&](int i, int k) { return v_[ix(i, k)]; };
  auto rho = [&](int i, int k) { return rho_[ix(i, k)]; };
  auto nsq = [&](int i, int k) { return nsq_[ix(i, k)]; };
  auto rho_levels = [&](int i, int k) { return rho_levels_[ix(i, k)]; };
  auto tl = [&](int i, int k) { return theta_levels_[ix(i, k)]; };
  auto dudt = [&](int i, int k) -> double& { return dudt_[ix(i, k)]; };
  auto dvdt = [&](int i, int k) -> double& { return dvdt_[ix(i, k)]; };
  auto dtdt = [&](int i, int k) -> double& { return dtdt_[ix(i, k)]; };

  const std::size_t n = std::size_t(points) * levels, n0 = std::size_t(points) * (levels + 1);
  std::vector<double> psi_(n), local_xstress_(n0), local_ystress_(n0);
  auto psi = [&](int i, int k) -> double& { return psi_[ix(i, k)]; };
  auto local_xstress = [&](int i, int k) -> double& { return local_xstress_[ix0(i, k)]; };
  auto local_ystress = [&](int i, int k) -> double& { return local_ystress_[ix0(i, k)]; };
  std::vector<double> zneu(points), fav(points), zav(points), zav1(points), zav_new(points), u_n(points),
      nav(points), uav(points), vav(points);
  std::vector<int> ktop_fb(points);
  std::vector<char> l_cont(points), l_cont2(points), l_cont3(points);

  double cpsi, spsi, ratio, modu, width, zzd1, dblk, wind, dzt, dzb, rdt, delta_z, dzz, ududt, vdvdt, uhat, vhat;

  if (tausx_d_on)
    for (int i = 1; i <= points; ++i) tausx_d[i - 1] = 0.0;
  if (tausy_d_on)
    for (int i = 1; i <= points; ++i) tausy_d[i - 1] = 0.0;
  if (fr_d_on)
    for (int i = 1; i <= points; ++i) fr_d[i - 1] = 0.0;
  if (bld_d_on)
    for (int i = 1; i <= points; ++i) bld_d[i - 1] = 0.0;
  if (bldt_d_on)
    for (int i = 1; i <= points; ++i) bldt_d[i - 1] = 0.0;
  if (du_dt_wake_on)
    for (int k = 1; k <= levels; ++k)
      for (int i = 1; i <= points; ++i) du_dt_wake[ix(i, k)] = 0.0;
  if (dv_dt_wake_on)
    for (int k = 1; k <= levels; ++k)
      for (int i = 1; i <= points; ++i) dv_dt_wake[ix(i, k)] = 0.0;
  // stress arrays here are (points, 0:levels)
  if (stress_ud_wake_on)
    for (int k = 0; k <= levels; ++k)
      for (int i = 1; i <= points; ++i) stress_ud_wake[ix0(i, k)] = 0.0;
  if (stress_vd_wake_on)
    for (int k = 0; k <= levels; ++k)
      for (int i = 1; i <= points; ++i) stress_vd_wake[ix0(i, k)] = 0.0;
  if (stress_ud_on || stress_ud_p_on)
    for (int k = 0; k <= levels; ++k)
      for (int i = 1; i <= points; ++i) stress_ud[ix0(i, k)] = 0.0;
  if (stress_vd_on)
    for (int k = 0; k <= levels; ++k)
      for (int i = 1; i <= points; ++i) stress_vd[ix0(i, k)] = 0.0;
  if (stress_ud_on || stress_ud_p_on || stress_ud_wake_on || tausx_d_on)
    for (int k = 0; k <= levels; ++k)
      for (int i = 1; i <= points; ++i) local_xstress(i, k) = 0.0;
  if (stress_vd_on || stress_vd_wake_on || tausy_d_on)
    for (int k = 0; k <= levels; ++k)
      for (int i = 1; i <= points; ++i) local_ystress(i, k) = 0.0;

  for (int k = 1; k <= levels; ++k)
    for (int i = 1; i <= points; ++i) {
      dudt(i, k) = 0.0;
      dvdt(i, k) = 0.0;
      dtdt(i, k) = 0.0;
    }
  for (int i = 1; i <= points; ++i) {
    zav_new[i - 1] = 0.0;
    zneu[i - 1] = 0.0;
    uav[i - 1] = 0.0;
    vav[i - 1] = 0.0;
    nav[i - 1] = 0.0;
    fav[i - 1] = -1.0;
    zb[i - 1] = 0.0;
    ktop_fb[i - 1] = 2;
    l_cont[i - 1] = true;
    l_cont2[i - 1] = true;
    l_cont3[i - 1] = true;
  }
  rdt = 1.0 / dt;

  // Depth of the near-surface neutral layer
  for (int k = 1; k <= levels; ++k)
    for (int i = 1; i <= points; ++i)
      if (l_drag[i - 1]) {
        if (l_cont[i - 1]) {
          if (nsq(i, k) < nsq_neutral) {
            zneu[i - 1] = rho_levels(i, k);
          } else {
            l_cont[i - 1] = false;
          }
        }
      }
  for (int i = 1; i <= points; ++i)
    if (l_drag[i - 1]) {
      if (zneu[i - 1] > mt_high[i - 1]) {
        zav1[i - 1] = zneu[i - 1];
      } else {
        zav1[i - 1] = mt_high[i - 1];
      }
      zav[i - 1] = zav1[i - 1];
    }

  // Iterate for the depth zav of the blocked layer
  for (int ii = 1; ii <= zav_iterate; ++ii) {
    for (int i = 1; i <= points; ++i) l_cont3[i - 1] = true;
    for (int k = 2; k <= levels - 1; ++k)
      for (int i = 1; i <= points; ++i)
        if (l_drag[i - 1]) {
          if (l_cont2[i - 1]) {
            if (l_cont3[i - 1]) {
              if (tl(i, k) < zav[i - 1]) {
                dzt = tl(i, k);
                if (k == 2) {
                  dzb = dzt;
                } else {
                  dzb = tl(i, k) - tl(i, k - 1);
                }
              } else {
                dzt = zav[i - 1];
                if (k == 2) {
                  dzb = dzt;
                } else {
                  dzb = zav[i - 1] - tl(i, k - 1);
                  ktop_fb[i - 1] = k;
                  l_cont3[i - 1] = false;
                }
              }
              uav[i - 1] = (uav[i - 1] * tl(i, k - 1) + u(i, k) * dzb) / dzt;
              vav[i - 1] = (vav[i - 1] * tl(i, k - 1) + v(i, k) * dzb) / dzt;
              nav[i - 1] = (nav[i - 1] * tl(i, k - 1) + nsq(i, k) * dzb) / dzt;
            }
          }
        }
    for (int i = 1; i <= points; ++i)
      if (l_drag[i - 1]) {
        if (l_cont2[i - 1]) {
          wind = (ulow[i - 1] * uav[i - 1] + vlow[i - 1] * vav[i - 1]) / modulow[i - 1];
          wind = std::fabs(wind);
          if (nav[i - 1] > nsq_neutral) {
            u_n[i - 1] = wind / std::sqrt(nav[i - 1]);
          } else {
            u_n[i - 1] = wind / std::sqrt(nsq_neutral);
          }
          u_n[i - 1] = fmax2(lambdaz_min, u_n[i - 1]);
          u_n[i - 1] = fmin2(lambdaz_max, u_n[i - 1]);
          zav_new[i - 1] = zav1[i - 1] + u_n[i - 1];
          if ((zav[i - 1] < zav_new[i - 1] * (1.0 + zav_converge)) &&
              (zav[i - 1] > zav_new[i - 1] * (1.0 - zav_converge))) {
            l_cont2[i - 1] = false;
          }
          zav[i - 1] = zav_new[i - 1];
        }
      }
  }

  // Blocked-layer depth zb from the Froude number
  for (int i = 1; i <= points; ++i) {
    l_cont[i - 1] = true;
    if (l_drag[i - 1]) {
      if (nav[i - 1] > 0.0) {
        fav[i - 1] = u_n[i - 1] / mt_high[i - 1];
      } else {
        fav[i - 1] = -1.0;
      }
      if ((fav[i - 1] > 0.0) && ((fcrit - fav[i - 1]) > 0.0)) {
        zb[i - 1] = mt_high[i - 1] * (1 - fav[i - 1] / fcrit);
      } else {
        zb[i - 1] = 0.0;
      }
      ktop_fb[i - 1] = 0;
    }
  }
  for (int k = 1; k <= levels; ++k)
    for (int i = 1; i <= points; ++i)
      if ((l_drag[i - 1]) && (zb[i - 1] > 0.0)) {
        if (l_cont[i - 1]) {
          if (rho_levels(i, k) >= zb[i - 1]) {
            ktop_fb[i - 1] = k;
            l_cont[i - 1] = false;
          }
          psi(i, k) = std::atan2(v(i, k), u(i, k));
          psi(i, k) = mtdir[i - 1] - psi(i, k);
        }
      }

  // Blocking drag
  for (int k = 1; k <= levels; ++k)
    for (int i = 1; i <= points; ++i)
      if ((l_drag[i - 1]) && (zb[i - 1] > 0.0)) {
        if (k < ktop_fb[i - 1]) {
          cpsi = fipow(std::cos(psi(i, k)), 2);
          spsi = 1.0 - cpsi;
          ratio = 0.0;
          if ((fipow(anis[i - 1], 2) * cpsi + spsi) != 0) {
            ratio = std::sqrt((cpsi + fipow(anis[i - 1], 2) * spsi) / (fipow(anis[i - 1], 2) * cpsi + spsi));
          }
          if (ratio != 0) {
            ratio = 2.0 - 1.0 / ratio;
          }
          if (ratio < 0) {
            ratio = 0.0;
          }
          modu = std::sqrt(fipow(uav[i - 1], 2) + fipow(vav[i - 1], 2));
          width = std::sqrt((zb[i - 1] - rho_levels(i, k)) / (rho_levels(i, k) + sd_orog[i - 1]));
          zzd1 = banis[i - 1] * cpsi + canis[i - 1] * spsi;
          dblk = -fbcd * ratio * slope[i - 1] / (2.0 * sd_orog[i - 1]) * width * zzd1 * 0.5;
          dblk = ((1.0 / (1.0 - dblk * modu * dt)) - 1.0) * rdt;
          dudt(i, k) = u(i, k) * dblk;
          dvdt(i, k) = v(i, k) * dblk;
        }
      }

  // Heating from the lost kinetic energy
  if (l_fb_heating) {
    for (int k = 1; k <= levels - 1; ++k)
      for (int i = 1; i <= points; ++i)
        if ((l_drag[i - 1]) && (zb[i - 1] > 0.0)) {
          dzb = tl(i, k) - rho_levels(i, k);
          dzt = rho_levels(i, k + 1) - tl(i, k);
          dzz = rho_levels(i, k + 1) - rho_levels(i, k);
          uhat = dzt * u(i, k) + dzb * u(i, k + 1);
          vhat = dzt * v(i, k) + dzb * v(i, k + 1);
          ududt = uhat * (dzt * dudt(i, k) + dzb * dudt(i, k + 1));
          vdvdt = vhat * (dzt * dvdt(i, k) + dzb * dvdt(i, k + 1));
          dtdt(i, k) = -(ududt + vdvdt) / (cp * dzz * dzz);
        }
  }

  // Diagnostics
  if (bld_d_on)
    for (int i = 1; i <= points; ++i)
      if (l_drag[i - 1]) bld_d[i - 1] = zb[i - 1];
  if (bldt_d_on)
    for (int i = 1; i <= points; ++i) {
      if ((dudt(i, 1) != 0.0) || (dvdt(i, 1) != 0.0)) {
        bldt_d[i - 1] = 100.0;
      } else {
        bldt_d[i - 1] = 0.0;
      }
    }
  if (fr_d_on)
    for (int i = 1; i <= points; ++i)
      if (l_drag[i - 1]) fr_d[i - 1] = fav[i - 1];
  if (du_dt_wake_on)
    for (int k = 1; k <= levels; ++k)
      for (int i = 1; i <= points; ++i)
        if (l_drag[i - 1] && k <= ktop_fb[i - 1]) du_dt_wake[ix(i, k)] = dudt(i, k);
  if (dv_dt_wake_on)
    for (int k = 1; k <= levels; ++k)
      for (int i = 1; i <= points; ++i)
        if (l_drag[i - 1] && k <= ktop_fb[i - 1]) dv_dt_wake[ix(i, k)] = dvdt(i, k);
  if (stress_ud_on || stress_ud_p_on || stress_ud_wake_on || tausx_d_on) {
    for (int k = levels - 1; k >= 0; --k)
      for (int i = 1; i <= points; ++i)
        if (l_drag[i - 1] && k <= ktop_fb[i - 1]) {
          if (k == 0) {
            delta_z = tl(i, k + 1);
          } else {
            delta_z = tl(i, k + 1) - tl(i, k);
          }
          local_xstress(i, k) = local_xstress(i, k + 1) - (dudt(i, k + 1) * rho(i, k + 1) * delta_z);
        }
    if (stress_ud_wake_on) {
      for (int k = 0; k <= levels - 1; ++k)
        for (int i = 1; i <= points; ++i) stress_ud_wake[ix0(i, k)] = local_xstress(i, k);
      for (int i = 1; i <= points; ++i) stress_ud_wake[ix0(i, levels)] = stress_ud_wake[ix0(i, levels - 1)];
    }
    if (stress_ud_on || stress_ud_p_on) {
      for (int k = 0; k <= levels - 1; ++k)
        for (int i = 1; i <= points; ++i) stress_ud[ix0(i, k)] = local_xstress(i, k);
      for (int i = 1; i <= points; ++i) stress_ud[ix0(i, levels)] = stress_ud[ix0(i, levels - 1)];
    }
    if (tausx_d_on)
      for (int i = 1; i <= points; ++i)
        if (l_drag[i - 1]) tausx_d[i - 1] = local_xstress(i, 0);
  }
  if (stress_vd_on || stress_vd_wake_on || tausy_d_on) {
    for (int k = levels - 1; k >= 0; --k)
      for (int i = 1; i <= points; ++i)
        if (l_drag[i - 1] && k <= ktop_fb[i - 1]) {
          if (k == 0) {
            delta_z = tl(i, k + 1);
          } else {
            delta_z = tl(i, k + 1) - tl(i, k);
          }
          local_ystress(i, k) = local_ystress(i, k + 1) - (dvdt(i, k + 1) * rho(i, k + 1) * delta_z);
        }
    if (stress_vd_wake_on) {
      for (int k = 0; k <= levels - 1; ++k)
        for (int i = 1; i <= points; ++i) stress_vd_wake[ix0(i, k)] = local_ystress(i, k);
      for (int i = 1; i <= points; ++i) stress_vd_wake[ix0(i, levels)] = stress_vd_wake[ix0(i, levels - 1)];
    }
    if (stress_vd_on) {
      for (int k = 0; k <= levels - 1; ++k)
        for (int i = 1; i <= points; ++i) stress_vd[ix0(i, k)] = local_ystress(i, k);
      for (int i = 1; i <= points; ++i) stress_vd[ix0(i, levels)] = stress_vd[ix0(i, levels - 1)];
    }
    if (tausy_d_on)
      for (int i = 1; i <= points; ++i)
        if (l_drag[i - 1]) tausy_d[i - 1] = local_ystress(i, 0);
  }
  (void)points_stress_ud_wake;
  (void)points_stress_vd_wake;
}

}  // namespace lfric::physics
