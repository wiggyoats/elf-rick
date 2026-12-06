// urbanz0 and get_us (JULES jules/science/surface/urbanz0.f90, get_us.f90).
#include "physics/jules/urbanz0_jls.hpp"

#include <algorithm>
#include <cmath>

#include "physics/jules/modules/jules_surface_types_mod.hpp"

namespace lfric::physics {

namespace {
constexpr double kappa2 = 0.16;  // urban_param_mod: von Karman constant squared
}

double get_us(double u1, double v1, double bht, double hwr, double z0m, double z0t, double z1_u, double disp,
              double u_us) {
  constexpr double alpha = 0.15;
  double uu, ud, uuw, udw, ut, vt, nu, rbulk1, rbulk2, aloncan1, aloncan2, uct, vct, pi;
  double wd, lt, hs, lr, var1, var2, log_inf;
  double lrw, ltw, hrh, lttw, z0h, scaler6, scaler7, scaler8, scaler6hat, r6hat, zref;
  double r[9];  // r(1:8), 1-based
  zref = 0.1 * bht;
  pi = 4.0 * std::atan(1.0);
  lrw = 3.0 * (2.0 * hwr / pi);
  ltw = 1.5 * (2.0 * hwr / pi);
  hrh = (lrw - 1.0) / (lrw - ltw);
  lrw = std::min(lrw, 1.0);
  ltw = std::min(ltw, 1.0);
  hrh = std::max(hrh, 0.0);
  hrh = std::min(hrh, 1.0);
  lttw = lrw + (1.0 - hrh) * std::sqrt(((lrw - ltw) * (lrw - ltw)) + hwr * hwr);
  ut = std::sqrt(u1 * u1 + v1 * v1) * 2.0 / pi;
  vt = std::sqrt(u1 * u1 + v1 * v1) * 2.0 / pi;
  log_inf = std::max(bht - disp, z0t);
  uct = ut * std::log(log_inf / z0t) / std::log(z1_u / z0t + 1.0);
  vct = vt * std::log(log_inf / z0t) / std::log(z1_u / z0t + 1.0);
  (void)uct;
  aloncan1 = vct * std::log(zref / z0m) / std::log(bht / z0m);
  aloncan2 = vct * (1.0 / (1.0 - (z0m / bht)) - 1.0 / std::log(bht / z0m));
  wd = bht / hwr;
  lr = 3.0 * bht;
  if (hwr <= 1.0 / 3.0) {
    lt = std::sqrt(3.25) * bht;
    hs = bht;
  } else if (1.0 / 3.0 < hwr && hwr <= 2.0 / 3.0) {
    lt = ((wd - lr / 2.0) * (wd - lr / 2.0)) * (((2.0 * bht / lr) * (2.0 * bht / lr)) + 1.0);
    lt = std::sqrt(lt);
    hs = 2.0 * (wd - lr / 2.0) * bht / lr;
  } else {
    lt = 0.0;
    hs = 0.0;
  }
  lt = 1.25 * lt;
  if (hwr <= 1.0 / 3.0) {
    if (lr == wd) lr = lr - 1.0e-5;
    ud = bht * std::exp(-alpha * lt / bht) * (1.0 - std::exp(-alpha * (wd - lr) / bht));
    ud = ud * uct / (alpha * (wd - lr));
    var1 = uct * std::log(zref / z0m) / std::log(bht / z0m);
    ud = std::max(ud, var1);
    udw = uct * std::exp(-alpha * (lt + wd - lr) / bht) * (1.0 - std::exp(-alpha)) / alpha;
    var2 = uct * ((1.0 / (1.0 - (z0m / bht))) - (1.0 / std::log(bht / z0m)));
    udw = std::max(udw, var2);
    uu = uct * bht * std::exp(-alpha * lt / bht) * (1.0 - std::exp(-alpha * lr / bht));
    uu = uu / (alpha * lr);
    uuw = uct * std::exp(-alpha * (lt + lr) / bht) * (1.0 - std::exp(-alpha));
    uuw = uuw / alpha;
  } else if (1.0 / 3.0 < hwr && hwr < 2.0 / 3.0) {
    if (hs == bht) hs = hs - 1.0e-5;
    udw = uct * bht * std::exp(-alpha * lt / bht) * (1.0 - std::exp(-alpha * hs / bht));
    udw = udw / (alpha * hs);
    log_inf = std::max((bht - hs), z0m);
    var2 = uct * (bht / hs - 1.0 / std::log(bht / z0m) - (bht - hs) * std::log(log_inf / z0m) / (hs * std::log(bht / z0m)));
    udw = std::max(udw, var2);
    ud = bht * std::exp(-alpha * lt / bht) * (1.0 - std::exp(-alpha * (bht - hs) / bht));
    ud = ud * uct / (alpha * (bht - hs));
    udw = (hs * udw + (bht - hs) * ud) / bht;
    uu = uct * bht * std::exp(-alpha * (lt + bht - hs) / bht) * (1.0 - std::exp(-alpha * wd / bht));
    uu = uu / (alpha * wd);
    uuw = uct * std::exp(-alpha * (lt + bht - hs + wd) / bht) * (1.0 - std::exp(-alpha));
    uuw = uuw / alpha;
  } else {
    nu = lr / (2.0 * wd);
    udw = uct * (1.0 - std::exp(-alpha)) / alpha;
    ud = udw;
    uu = uct * bht * std::exp(-nu * alpha) * (1.0 - std::exp(-nu * alpha * wd / bht));
    uu = uu / (nu * alpha * wd);
    uuw = uct * std::exp(-nu * alpha * (bht + wd) / bht) * (1.0 - std::exp(-nu * alpha));
    uuw = uuw / (nu * alpha);
  }
  uu = std::sqrt(uu * uu + aloncan1 * aloncan1);
  ud = std::sqrt(ud * ud + aloncan1 * aloncan1);
  uuw = std::sqrt(uuw * uuw + aloncan2 * aloncan2);
  udw = std::sqrt(udw * udw + aloncan2 * aloncan2);
  r[5] = (1.0 - uu) * (u_us * u_us);
  r[5] = r[5] / (1.0 + lttw - ltw);
  z0h = 0.1 * z0m;
  r[8] = std::log(zref / z0m) * std::log(zref / z0h);
  r[3] = r[8] / (uuw * kappa2);
  r[4] = r[8] / (uu * kappa2);
  r[6] = r[8] / (udw * kappa2);
  r[8] = r[8] / (ud * kappa2);
  r[7] = (1.0 - udw) * (u_us * u_us);
  r[3] = r[3] / hwr;
  r[4] = r[4] / (std::min(lr, wd) / wd);
  r[5] = r[5] / (std::min(lr / 2.0, wd) / wd);
  scaler6hat = std::max(1.0e-3, (bht - hs) / wd);
  scaler6 = std::max(1.0e-3, hs / wd);
  scaler7 = std::max(1.0e-3, (wd - std::min(lr / 2.0, wd)) / wd);
  scaler8 = std::max(1.0e-3, (wd - std::min(lr, wd)) / wd);
  r6hat = r[6] / scaler6hat;
  r[6] = r[6] / scaler6;
  r[7] = r[7] / scaler7;
  r[8] = r[8] / scaler8;
  rbulk1 = (r[3] * r[4] * r6hat) / ((r[3] * r[4]) + (r[3] * r6hat) + (r[4] * r6hat));
  rbulk1 = rbulk1 + r[5];
  rbulk2 = (r[6] * r[8]) / (r[6] + r[8]);
  rbulk2 = rbulk2 + r[7];
  double rbulk = (1.0 / rbulk1) + (1.0 / rbulk2);
  rbulk = 1.0 / rbulk;
  return rbulk;
}

void urbanz0(int n, double z1_uv, double z1_tq, double hgt, double hwr, double disp, double z0m, double ztm,
             double& zth) {
  using jules_surface_types_mod::urban_canyon;
  using jules_surface_types_mod::urban_roof;
  if (!(z0m - (1.0e-6) <= ztm)) return;
  const double zref = 0.1 * hgt;
  const double u_us = std::log(z1_uv / ztm + 1.0) / std::sqrt(kappa2);
  double zth_h;
  if (n == urban_roof) {
    const double roof_log = std::max((1.1 * hgt - disp), ztm);
    const double fz1_roof = std::log(roof_log / ztm) / std::log(z1_uv / ztm + 1.0);
    double ures1_roof = std::log(zref / z0m + 1.0) * std::log((zref + z0m) / (0.1 * z0m));
    ures1_roof = ures1_roof / (kappa2 * fz1_roof);
    const double ures3_roof = (1.0 - fz1_roof) * (u_us * u_us);
    const double urest_roof = ures1_roof + ures3_roof;
    zth_h = kappa2 * urest_roof / std::log(z1_uv / ztm + 1.0);
    zth_h = (z1_tq + ztm) / (std::exp(zth_h) * hgt);
    zth = zth_h * hgt;
    zth = std::max(zth, 1.0e-30);
    if (hwr < (1.0 / 3.0)) zth = std::min(zth, 0.1 * z0m);
  } else if (n == urban_canyon) {
    const double urest_can = get_us(1.0, 0.0, hgt, hwr, z0m, ztm, z1_uv, disp, u_us);
    zth_h = kappa2 * urest_can / std::log(z1_uv / ztm + 1.0);
    zth_h = (z1_tq + ztm) / (hgt * std::exp(zth_h));
    zth = zth_h * hgt;
    zth = std::max(zth, 1.0e-30);
    if (hwr < (1.0 / 3.0)) zth = std::min(zth, 0.1 * z0m);
  }
}

}  // namespace lfric::physics
