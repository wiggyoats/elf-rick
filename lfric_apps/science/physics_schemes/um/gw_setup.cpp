// gw_setup (UM gravity_wave_drag/gw_setup.f90)
#include "science/physics_schemes/um/gw_setup.hpp"

#include <cfloat>
#include <cmath>
#include <stdexcept>
#include <vector>

#include "support/fortran.hpp"
#include "science/physics_schemes/um/modules/g_wave_input_mod.hpp"
#include "science/physics_schemes/um/modules/lsprec_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"

namespace lfric::physics {

void gw_setup(int levels, int points, int gw_seg_size, const double* u_, const double* v_, const double* rho_,
              const double* theta_, const double* temp_, const double* q_, const double* qcl_, const double* qcf_,
              const double* press_, double* nsq_, double* nsq_dry_, double* nsq_unsat_, double* nsq_sat_,
              double* dzcond_, bool* l_lapse_, int* kbot, double* ulow, double* vlow, double* rholow, double* nlow,
              double* psilow, double* psi1, double* modu, const double* theta_levels_, const double* sd_orog,
              const double* grad_xx, const double* grad_xy, const double* grad_yy, double* mt_high, double* slope,
              double* anis, double* banis, double* canis, double* mtdir, int* ktop, bool* l_drag, double nsigma,
              double* u_s_d, bool u_s_d_on, int /*points_u_s_d*/, double* v_s_d, bool v_s_d_on,
              int /*points_v_s_d*/) {
  using planet_constants_mod::cp;
  using planet_constants_mod::g;
  using planet_constants_mod::r;
  using planet_constants_mod::repsilon;
  using planet_constants_mod::rv;
  using g_wave_input_mod::i_moist;
  // lc, zerodegc, qcfmin are real_lsprec (float): they are promoted where they meet a double
  constexpr float lc = lsprec_mod::lc, zerodegc = lsprec_mod::zerodegc, qcfmin = lsprec_mod::qcfmin;
  constexpr double a1 = 17.625, b1 = 243.04, c1 = 610.94, conthetav = 0.61;

  // (gw_seg_size, levels) arrays, 1-based
  auto ix = [&](int i, int k) { return std::size_t(i - 1) + std::size_t(k - 1) * gw_seg_size; };
  auto u = [&](int i, int k) { return u_[ix(i, k)]; };
  auto v = [&](int i, int k) { return v_[ix(i, k)]; };
  auto rho = [&](int i, int k) { return rho_[ix(i, k)]; };
  auto theta = [&](int i, int k) { return theta_[ix(i, k)]; };
  auto temp = [&](int i, int k) { return temp_[ix(i, k)]; };
  auto q = [&](int i, int k) { return q_[ix(i, k)]; };
  auto qcl = [&](int i, int k) { return qcl_[ix(i, k)]; };
  auto qcf = [&](int i, int k) { return qcf_[ix(i, k)]; };
  auto press = [&](int i, int k) { return press_[ix(i, k)]; };
  auto tl = [&](int i, int k) { return theta_levels_[ix(i, k)]; };
  auto nsq = [&](int i, int k) -> double& { return nsq_[ix(i, k)]; };
  auto nsq_dry = [&](int i, int k) -> double& { return nsq_dry_[ix(i, k)]; };
  auto nsq_unsat = [&](int i, int k) -> double& { return nsq_unsat_[ix(i, k)]; };
  auto nsq_sat = [&](int i, int k) -> double& { return nsq_sat_[ix(i, k)]; };
  auto dzcond = [&](int i, int k) -> double& { return dzcond_[ix(i, k)]; };
  auto l_lapse = [&](int i, int k) -> bool& { return l_lapse_[ix(i, k)]; };

  const std::size_t n = std::size_t(points) * levels;
  std::vector<double> qtotal_(n), drydz_(n), satdz_(n), thetav_(n), salr_(n);
  auto qtotal = [&](int i, int k) -> double& { return qtotal_[ix(i, k)]; };
  auto drydz = [&](int i, int k) -> double& { return drydz_[ix(i, k)]; };
  auto satdz = [&](int i, int k) -> double& { return satdz_[ix(i, k)]; };
  auto thetav = [&](int i, int k) -> double& { return thetav_[ix(i, k)]; };
  auto salr = [&](int i, int k) -> double& { return salr_[ix(i, k)]; };
  // routine-level scalars (they keep their values between iterations)
  double esat = 0, qsat = 0, tc = 0, tcloud = 0, tdew = 0, tdewc = 0, dewlr = 0, dqldz = 0, dalr = 0;
  double lmk, lml, lmm, plm, mlm, dzt, dzb, dzu;

  const double smallp = double(FLT_EPSILON) / 100.0;  // epsilon(real4) / 100.0

  for (int k = 1; k <= levels; ++k)
    for (int i = 1; i <= points; ++i) {
      nsq(i, k) = 0.0;
      nsq_dry(i, k) = 0.0;
    }
  if (u_s_d_on)
    for (int i = 1; i <= points; ++i) u_s_d[i - 1] = 0.0;
  if (v_s_d_on)
    for (int i = 1; i <= points; ++i) v_s_d[i - 1] = 0.0;
  for (int i = 1; i <= points; ++i) {
    ulow[i - 1] = 0.0;
    vlow[i - 1] = 0.0;
    rholow[i - 1] = 0.0;
    psilow[i - 1] = 0.0;
    psi1[i - 1] = 0.0;
    nlow[i - 1] = 0.0;
    anis[i - 1] = 1.0;
    banis[i - 1] = 0.0;
    canis[i - 1] = 0.0;
    slope[i - 1] = 0.0;
    mtdir[i - 1] = 0.0;
    ktop[i - 1] = 2;
    kbot[i - 1] = 1;
    mt_high[i - 1] = nsigma * sd_orog[i - 1];
    l_drag[i - 1] = true;
    if ((mt_high[i - 1] <= 0.0) || (u(i, 1) == 0.0)) l_drag[i - 1] = false;
  }
  if (i_moist != 0 && i_moist != 1 && i_moist != 2) throw std::runtime_error("gw_setup: i_moist not set");
  if (i_moist == 1 || i_moist == 2) {
    for (int k = 1; k <= levels; ++k)
      for (int i = 1; i <= points; ++i) {
        nsq_unsat(i, k) = 0.0;
        nsq_sat(i, k) = 0.0;
        dzcond(i, k) = 0.0;
        satdz(i, k) = 0.0;
        drydz(i, k) = 0.0;
        qtotal(i, k) = q(i, k) + qcl(i, k) + qcf(i, k);
        thetav(i, k) = theta(i, k) * (1.0 + (conthetav * q(i, k)) - qcl(i, k) - qcf(i, k));
        salr(i, k) = 0.0;
        l_lapse(i, k) = false;
      }
    esat = 0.0;
    qsat = 0.0;
    tc = 0.0;
    tdew = 0.0;
    tdewc = 0.0;
    dewlr = 0.0;
    tcloud = 0.0;
    dqldz = 0.0;
    dalr = g / cp;
  }

  // Sub-grid orography parameters
  for (int i = 1; i <= points; ++i) {
    if (l_drag[i - 1]) {
      lmk = 0.5 * (grad_xx[i - 1] + grad_yy[i - 1]);
      lml = 0.5 * (grad_xx[i - 1] - grad_yy[i - 1]);
      lmm = grad_xy[i - 1];
      plm = lmk + std::sqrt(fipow(lml, 2) + fipow(lmm, 2));
      mlm = std::fabs(lmk - std::sqrt(fipow(lml, 2) + fipow(lmm, 2)));
      slope[i - 1] = std::sqrt(plm);
      if (slope[i - 1] == 0.0) l_drag[i - 1] = false;
      if ((std::fabs(lmm) <= smallp) && (std::fabs(lml) <= smallp)) {
        mtdir[i - 1] = 0.0;
      } else {
        mtdir[i - 1] = 0.5 * std::atan2(lmm, lml);
      }
      if (plm <= smallp) {
        anis[i - 1] = 1.0;
      } else {
        anis[i - 1] = std::sqrt(mlm / plm);
      }
      banis[i - 1] = 1 - 0.18 * anis[i - 1] - 0.04 * fipow(anis[i - 1], 2);
      canis[i - 1] = 0.48 * anis[i - 1] + 0.3 * fipow(anis[i - 1], 2);
    }
  }

  // Dry buoyancy frequency
  for (int k = 2; k <= levels - 1; ++k)
    for (int i = 1; i <= points; ++i)
      if (l_drag[i - 1])
        nsq_dry(i, k) = 2.0 * g * (theta(i, k) - theta(i, k - 1)) /
                        ((theta(i, k) + theta(i, k - 1)) * (tl(i, k) - tl(i, k - 1)));
  for (int i = 1; i <= points; ++i) {
    nsq_dry(i, 1) = nsq_dry(i, 2);
    nsq_dry(i, levels) = nsq_dry(i, levels - 1);
  }

  if (i_moist == 1 || i_moist == 2) {
    // Saturated adiabatic lapse rate; where it is below the dry rate, latent heating matters
    for (int k = 1; k <= levels; ++k)
      for (int i = 1; i <= points; ++i)
        if (l_drag[i - 1]) {
          salr(i, k) = g * ((r * fipow(temp(i, k), 2)) + (lc * q(i, k) * temp(i, k))) /
                       ((cp * r * fipow(temp(i, k), 2)) + (double(lc * lc) * q(i, k) * repsilon));
          if ((100.0 * (dalr - salr(i, k)) / salr(i, k)) > 0.3) l_lapse(i, k) = true;
        }
    for (int k = 1; k <= levels; ++k)
      for (int i = 1; i <= points; ++i)
        if (l_drag[i - 1] && l_lapse(i, k) && q(i, k) > 0.0) {
          tc = temp(i, k) - zerodegc;
          esat = c1 * std::exp(a1 * tc / (tc + b1));
          qsat = repsilon * esat / press(i, k);
          if ((q(i, k) / qsat) < 1.0) {  // Sub-saturated air
            tdewc = b1 * (std::log(q(i, k) / qsat) + (a1 * tc / (b1 + tc))) /
                    (a1 - std::log(q(i, k) / qsat) - (a1 * tc / (b1 + tc)));
            tdew = tdewc + zerodegc;
            dewlr = (tdew * tdew * g * rv) / (lc * r * temp(i, k));
            dzcond(i, k) = fmax2((temp(i, k) - tdew) / (dalr - dewlr), 0.0);
            satdz(i, k) = fmax2((mt_high[i - 1] - dzcond(i, k)), 0.0);
            drydz(i, k) = fmin2(dzcond(i, k), mt_high[i - 1]);
          } else {  // Air already saturated
            satdz(i, k) = mt_high[i - 1];
            drydz(i, k) = 0.0;
            if (qcl(i, k) > qcfmin) {
              dqldz = fmax2(0.0, ((salr(i, k) * (repsilon + qsat) * qsat * lc) / (r * temp(i, k) * 2)) -
                                     ((qsat * press(i, k) * g) / ((press(i, k) - esat) * (r * temp(i, k)))));
              dzcond(i, k) = -qcl(i, k) / dqldz;
            } else {
              dzcond(i, k) = 0.0;
            }
          }
        }
    for (int k = 2; k <= levels - 1; ++k)
      for (int i = 1; i <= points; ++i)
        if (l_drag[i - 1]) {
          nsq_unsat(i, k) = 2.0 * g * (thetav(i, k) - thetav(i, k - 1)) /
                            ((thetav(i, k) + thetav(i, k - 1)) * (tl(i, k) - tl(i, k - 1)));
          if (nsq_unsat(i, k) > nsq_dry(i, k)) nsq_unsat(i, k) = nsq_dry(i, k);
          if (l_lapse(i, k) && satdz(i, k) > 0.0 && q(i, k) > 0.0) {
            if (dzcond(i, k) > 0.0) {
              tcloud = temp(i, k) - (dalr * dzcond(i, k));
            } else {
              tcloud = temp(i, k);
            }
            salr(i, k) = g * ((r * fipow(tcloud, 2)) + (lc * q(i, k) * tcloud)) /
                         ((cp * r * fipow(tcloud, 2)) + (double(lc * lc) * q(i, k) * repsilon));
            nsq_sat(i, k) = salr(i, k) + ((temp(i, k) - temp(i, k - 1)) / (tl(i, k) - tl(i, k - 1)));
            nsq_sat(i, k) = nsq_sat(i, k) * ((g * 2.0) / (temp(i, k) + temp(i, k - 1)));
            nsq_sat(i, k) = nsq_sat(i, k) * (1.0 + (lc * q(i, k)) / (r * tcloud));
            nsq_sat(i, k) = nsq_sat(i, k) - (g / (1.0 + qtotal(i, k))) * (qtotal(i, k) - qtotal(i, k - 1)) /
                                                (tl(i, k) - tl(i, k - 1));
            if (nsq_sat(i, k) > nsq_unsat(i, k)) nsq_sat(i, k) = nsq_unsat(i, k);
          } else {
            nsq_sat(i, k) = nsq_unsat(i, k);
          }
        }
    for (int i = 1; i <= points; ++i) {
      nsq_unsat(i, 1) = nsq_unsat(i, 2);
      nsq_sat(i, 1) = nsq_sat(i, 2);
      nsq_unsat(i, levels) = nsq_unsat(i, levels - 1);
      nsq_sat(i, levels) = nsq_sat(i, levels - 1);
    }
    for (int k = 1; k <= levels; ++k)
      for (int i = 1; i <= points; ++i)
        if (l_drag[i - 1]) {
          if (l_lapse(i, k) && satdz(i, k) > 0.0 && q(i, k) > 0.0) {
            nsq(i, k) = ((nsq_unsat(i, k) * drydz(i, k)) + (nsq_sat(i, k) * satdz(i, k))) / mt_high[i - 1];
          } else {
            nsq(i, k) = nsq_unsat(i, k);
          }
        }
  } else {  // Dry NSQ
    for (int k = 1; k <= levels; ++k)
      for (int i = 1; i <= points; ++i) nsq(i, k) = nsq_dry(i, k);
  }

  // Levels at half mountain height (kbot) and above the mountain top (ktop)
  for (int k = 1; k <= levels; ++k)
    for (int i = 1; i <= points; ++i)
      if (l_drag[i - 1]) {
        if (tl(i, k) <= 0.5 * mt_high[i - 1]) kbot[i - 1] = k;
        if (tl(i, k) < mt_high[i - 1]) ktop[i - 1] = k + 1;
      }

  // Low-level averages between 0.5*mt_high and mt_high
  for (int k = 2; k <= levels - 1; ++k)
    for (int i = 1; i <= points; ++i)
      if (l_drag[i - 1]) {
        if ((k > kbot[i - 1]) && (k <= ktop[i - 1])) {
          dzt = tl(i, k) - 0.5 * mt_high[i - 1];
          dzb = tl(i, k) - tl(i, k - 1);
          if (k == kbot[i - 1] + 1) {
            dzu = 0;
            dzb = dzt;
          } else {
            dzu = tl(i, k - 1) - 0.5 * mt_high[i - 1];
          }
          if (k == ktop[i - 1]) {
            if (k == kbot[i - 1] + 1) {
              dzb = dzt;
            } else {
              dzt = mt_high[i - 1] - 0.5 * mt_high[i - 1];
              dzb = mt_high[i - 1] - tl(i, k - 1);
            }
          }
          ulow[i - 1] = (ulow[i - 1] * dzu + u(i, k) * dzb) / dzt;
          vlow[i - 1] = (vlow[i - 1] * dzu + v(i, k) * dzb) / dzt;
          rholow[i - 1] = (rholow[i - 1] * dzu + rho(i, k) * dzb) / dzt;
          nlow[i - 1] = (nlow[i - 1] * dzu + nsq(i, k) * dzb) / dzt;
        }
      }
  for (int i = 1; i <= points; ++i)
    if (l_drag[i - 1]) {
      modu[i - 1] = std::sqrt(fipow(ulow[i - 1], 2) + fipow(vlow[i - 1], 2));
      if (modu[i - 1] <= 0.0) l_drag[i - 1] = false;
      psi1[i - 1] = std::atan2(vlow[i - 1], ulow[i - 1]);
      psilow[i - 1] = mtdir[i - 1] - psi1[i - 1];
      if (nlow[i - 1] > 0.0) {
        nlow[i - 1] = std::sqrt(nlow[i - 1]);
      } else {
        nlow[i - 1] = 0.0;
        l_drag[i - 1] = false;
      }
    }
  if (u_s_d_on)
    for (int i = 1; i <= points; ++i) u_s_d[i - 1] = ulow[i - 1];
  if (v_s_d_on)
    for (int i = 1; i <= points; ++i) v_s_d[i - 1] = vlow[i - 1];
}

}  // namespace lfric::physics
