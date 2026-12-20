// gw_wave (UM gravity_wave_drag/gw_wave.f90)
#include "science/physics_schemes/um/gw_wave.hpp"

#include <cmath>
#include <stdexcept>
#include <vector>

#include "support/fortran.hpp"
#include "science/physics_schemes/um/modules/c_gwave_mod.hpp"
#include "science/physics_schemes/um/modules/conversions_mod.hpp"
#include "science/physics_schemes/um/modules/g_wave_input_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"

namespace lfric::physics {

void gw_wave(int levels, int points, int gw_seg_size, const double* u_, const double* v_, const double* rho_,
             const double* nsq_dry_, const double* nsq_unsat_, const double* nsq_sat_, const double* dzcond_,
             const bool* l_lapse_, const int* kbot, const double* ulow, const double* vlow, const double* rholow,
             const double* psi1, const double* psilow, double* nlow, const double* modu, const int* ktop,
             const double* rho_levels_, const double* theta_levels_, double /*delta_lambda*/, double /*delta_phi*/,
             const double* /*latitude*/, const double* mt_high, const double* sd_orog, const double* slope,
             const double* zb, const double* banis, const double* canis, const double* /*orog_f1*/,
             const double* /*orog_f2*/, const double* /*orog_f3*/, const double* /*orog_amp*/, double* dudt_,
             double* dvdt_, double* dtdt_, bool l_dynbeta, bool l_nonhydro, bool l_smooth, double fsat,
             double gsharp, bool* l_drag, bool l_gw_heating, double* du_dt_satn, int /*points_du_dt_satn*/,
             bool du_dt_satn_on, bool du_dt_satn_p_on, double* dv_dt_satn, int /*points_dv_dt_satn*/,
             bool dv_dt_satn_on, double* stress_ud, int /*points_stress_ud*/, bool stress_ud_on,
             bool stress_ud_p_on, double* stress_vd, int /*points_stress_vd*/, bool stress_vd_on,
             double* stress_ud_satn, int /*points_stress_ud_satn*/, bool stress_ud_satn_on, double* stress_vd_satn,
             int /*points_stress_vd_satn*/, bool stress_vd_satn_on, double* tausx_d, bool tausx_d_on,
             int /*points_tausx_d*/, double* tausy_d, bool tausy_d_on, int /*points_tausy_d*/, double* nsq_s_d,
             bool nsq_s_d_on, int /*points_nsq_s_d*/) {
  using c_gwave_mod::beta_fix;
  using c_gwave_mod::frac_wl;
  using c_gwave_mod::lambdaz_max;
  using c_gwave_mod::lambdaz_min;
  using c_gwave_mod::nsq_neutral;
  using conversions_mod::pi;
  using g_wave_input_mod::i_moist;
  using planet_constants_mod::cp;

  // the options that the UM hard-wires off in LFRic (kernel: nonhydro = dynbeta = .false.) and the scale-aware scheme
  if (l_nonhydro || l_dynbeta) throw std::runtime_error("gw_wave: nonhydrostatic / dynamic beta not ported");
  if (g_wave_input_mod::scale_aware) throw std::runtime_error("gw_wave: scale_aware not ported");
  if (i_moist == 2) throw std::runtime_error("gw_wave: i_moist = 2 (include_moisture = 'moist') not ported");
  if (i_moist != 0 && i_moist != 1) throw std::runtime_error("gw_wave: i_moist not set");
  if (stress_ud_on || stress_ud_p_on || stress_vd_on || tausx_d_on || tausy_d_on)
    throw std::runtime_error("gw_wave: total-stress and surface-stress diagnostics not ported");

  auto ix = [&](int i, int k) { return std::size_t(i - 1) + std::size_t(k - 1) * gw_seg_size; };  // (gw_seg_size, levels)
  auto ix0 = [&](int i, int k) { return std::size_t(i - 1) + std::size_t(k) * points; };          // (points, 0:levels)
  auto u = [&](int i, int k) { return u_[ix(i, k)]; };
  auto v = [&](int i, int k) { return v_[ix(i, k)]; };
  auto rho = [&](int i, int k) { return rho_[ix(i, k)]; };
  auto nsq_dry = [&](int i, int k) { return nsq_dry_[ix(i, k)]; };
  auto nsq_unsat = [&](int i, int k) { return nsq_unsat_[ix(i, k)]; };
  auto nsq_sat = [&](int i, int k) { return nsq_sat_[ix(i, k)]; };
  auto dzcond = [&](int i, int k) { return dzcond_[ix(i, k)]; };
  auto l_lapse = [&](int i, int k) { return bool(l_lapse_[ix(i, k)]); };
  auto rho_levels = [&](int i, int k) { return rho_levels_[ix(i, k)]; };
  auto tl = [&](int i, int k) { return theta_levels_[ix(i, k)]; };
  auto dudt = [&](int i, int k) -> double& { return dudt_[ix(i, k)]; };
  auto dvdt = [&](int i, int k) -> double& { return dvdt_[ix(i, k)]; };
  auto dtdt = [&](int i, int k) -> double& { return dtdt_[ix(i, k)]; };

  const std::size_t n = std::size_t(points) * levels, n0 = std::size_t(points) * (levels + 1);
  std::vector<double> wave_amp_(n), lambdaz_(n), tau_(n), nonhyd_(n), spd_(n), nn_(n), deltaz_(n), u_n_(n),
      nsq_(n), dudt_gw_(n), dvdt_gw_(n), local_xstress_(n0), local_ystress_(n0);
  std::vector<int> khigh_(n), klow_(n);
  auto wave_amp = [&](int i, int k) -> double& { return wave_amp_[ix(i, k)]; };
  auto lambdaz = [&](int i, int k) -> double& { return lambdaz_[ix(i, k)]; };
  auto tau = [&](int i, int k) -> double& { return tau_[ix(i, k)]; };
  auto nonhyd = [&](int i, int k) -> double& { return nonhyd_[ix(i, k)]; };
  auto spd = [&](int i, int k) -> double& { return spd_[ix(i, k)]; };
  auto nn = [&](int i, int k) -> double& { return nn_[ix(i, k)]; };  // n(points, levels)
  auto deltaz = [&](int i, int k) -> double& { return deltaz_[ix(i, k)]; };
  auto u_n = [&](int i, int k) -> double& { return u_n_[ix(i, k)]; };
  auto nsq = [&](int i, int k) -> double& { return nsq_[ix(i, k)]; };
  auto dudt_gw = [&](int i, int k) -> double& { return dudt_gw_[ix(i, k)]; };
  auto dvdt_gw = [&](int i, int k) -> double& { return dvdt_gw_[ix(i, k)]; };
  auto local_xstress = [&](int i, int k) -> double& { return local_xstress_[ix0(i, k)]; };
  auto local_ystress = [&](int i, int k) -> double& { return local_ystress_[ix0(i, k)]; };
  auto khigh = [&](int i, int k) -> int& { return khigh_[ix(i, k)]; };
  auto klow = [&](int i, int k) -> int& { return klow_[ix(i, k)]; };
  std::vector<double> k_wave(points), heff(points), pd1(points), pd2(points), pdmod(points), tau_sfc(points);
  std::vector<char> l_cont(points), l_cont2(points);

  double maxgwdlev, uacc, vacc, rhoav, rhob, rhob_l, ub, vb, spsi, scpsi, ztau, zvt1, zvt2, ztemp, amplow, acrit,
      dzb, dzu, dzl, uhat, vhat, ududt, vdvdt, dzt, drydz, satdz, dz;
  int kl;

  if (stress_ud_satn_on)
    for (int k = 0; k <= levels; ++k)
      for (int i = 1; i <= points; ++i) stress_ud_satn[ix0(i, k)] = 0.0;
  if (stress_vd_satn_on)
    for (int k = 0; k <= levels; ++k)
      for (int i = 1; i <= points; ++i) stress_vd_satn[ix0(i, k)] = 0.0;
  if (du_dt_satn_on || du_dt_satn_p_on)
    for (int k = 1; k <= levels; ++k)
      for (int i = 1; i <= points; ++i) du_dt_satn[ix(i, k)] = 0.0;
  if (dv_dt_satn_on)
    for (int k = 1; k <= levels; ++k)
      for (int i = 1; i <= points; ++i) dv_dt_satn[ix(i, k)] = 0.0;
  if (stress_ud_satn_on)
    for (int k = 0; k <= levels; ++k)
      for (int i = 1; i <= points; ++i) local_xstress(i, k) = 0.0;
  if (stress_vd_satn_on)
    for (int k = 0; k <= levels; ++k)
      for (int i = 1; i <= points; ++i) local_ystress(i, k) = 0.0;
  for (int k = 1; k <= levels; ++k)
    for (int i = 1; i <= points; ++i) {
      tau(i, k) = 0.0;
      nonhyd(i, k) = 0.0;
      dudt_gw(i, k) = 0.0;
      dvdt_gw(i, k) = 0.0;
    }
  if (nsq_s_d_on)
    for (int i = 1; i <= points; ++i) nsq_s_d[i - 1] = 0.0;
  maxgwdlev = 1.0e10;

  for (int k = 1; k <= levels; ++k)
    for (int i = 1; i <= points; ++i)
      if (l_drag[i - 1]) nsq(i, k) = nsq_dry(i, k);

  // Directional terms
  for (int i = 1; i <= points; ++i)
    if (l_drag[i - 1]) {
      heff[i - 1] = mt_high[i - 1] - zb[i - 1];
      scpsi = std::sin(psilow[i - 1]) * std::cos(psilow[i - 1]);
      spsi = fipow(std::sin(psilow[i - 1]), 2);
      pd1[i - 1] = banis[i - 1] - (banis[i - 1] - canis[i - 1]) * spsi;
      pd2[i - 1] = (banis[i - 1] - canis[i - 1]) * scpsi;
      pdmod[i - 1] = std::sqrt(fipow(pd1[i - 1], 2) + fipow(pd2[i - 1], 2));
      k_wave[i - 1] = slope[i - 1] / mt_high[i - 1];
    }

  if (i_moist == 1 || i_moist == 2) {
    // Moist buoyancy frequency from the displacement above the blocked layer
    for (int k = 1; k <= levels; ++k)
      for (int i = 1; i <= points; ++i)
        if (l_drag[i - 1]) {
          if (l_lapse(i, k)) {
            if (dzcond(i, k) >= 0.0) {
              drydz = fmin2(dzcond(i, k), heff[i - 1]);
              satdz = fmax2(heff[i - 1] - drydz, 0.0);
              nsq(i, k) = ((nsq_unsat(i, k) * drydz) + (nsq_sat(i, k) * satdz)) / (heff[i - 1]);
            } else {
              nsq(i, k) = nsq_sat(i, k);
            }
          } else {
            nsq(i, k) = nsq_unsat(i, k);
          }
        }
    for (int i = 1; i <= points; ++i) nlow[i - 1] = 0.0;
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
            nlow[i - 1] = (nlow[i - 1] * dzu + nsq(i, k) * dzb) / dzt;
          }
        }
    for (int i = 1; i <= points; ++i)
      if (l_drag[i - 1]) {
        if (nlow[i - 1] > 0.0) {
          nlow[i - 1] = std::sqrt(nlow[i - 1]);
        } else {
          nlow[i - 1] = 0.0;
          l_drag[i - 1] = false;
        }
      }
  }

  // Surface stress (not scale aware)
  for (int i = 1; i <= points; ++i)
    if (l_drag[i - 1]) {
      ztau = rholow[i - 1] * modu[i - 1] * nlow[i - 1] * (0.25 * fipow(heff[i - 1], 2)) *
             (slope[i - 1] / sd_orog[i - 1]) * gsharp;
      tau_sfc[i - 1] = ztau * pdmod[i - 1];
    }

  // Wind resolved in the direction of the low-level stress
  for (int k = 1; k <= levels - 1; ++k)
    for (int i = 1; i <= points; ++i)
      if (l_drag[i - 1]) {
        dzl = tl(i, k) - rho_levels(i, k);
        dzu = rho_levels(i, k + 1) - tl(i, k);
        dzb = rho_levels(i, k + 1) - rho_levels(i, k);
        ub = (dzu * u(i, k) + dzl * u(i, k + 1)) / dzb;
        vb = (dzu * v(i, k) + dzl * v(i, k + 1)) / dzb;
        zvt1 = ulow[i - 1] * ub + vlow[i - 1] * vb;
        zvt2 = -vlow[i - 1] * ub + ulow[i - 1] * vb;
        spd(i, k) = (zvt1 * pd1[i - 1] + zvt2 * pd2[i - 1]) / (modu[i - 1] * pdmod[i - 1]);
      }

  for (int k = 1; k <= levels - 1; ++k)
    for (int i = 1; i <= points; ++i)
      if (l_drag[i - 1]) {
        if (k < ktop[i - 1]) {
          if ((nsq(i, k) <= nsq_neutral) || (spd(i, k + 1) * spd(i, k) <= 0.0)) {
            tau(i, k) = 0.0;
            wave_amp(i, k) = 0.0;
          } else {
            wave_amp(i, k) = fmax2(0.0, heff[i - 1]);
            tau(i, k) = tau_sfc[i - 1];
          }
        } else if (k == ktop[i - 1]) {
          wave_amp(i, k) = fmax2(0.0, heff[i - 1]);
        } else if (k > ktop[i - 1]) {
          wave_amp(i, k) = 0.0;
        }
      }

  // i_moist == 1: the moist N is used for nlow only; the wave propagation uses the dry N
  if (i_moist == 1) {
    for (int k = 1; k <= levels; ++k)
      for (int i = 1; i <= points; ++i)
        if (l_drag[i - 1]) nsq(i, k) = nsq_dry(i, k);
  }

  for (int k = 1; k <= levels - 1; ++k)
    for (int i = 1; i <= points; ++i)
      if (l_drag[i - 1]) {
        if (nsq(i, k) > nsq_neutral) {
          nn(i, k) = std::sqrt(nsq(i, k));
          u_n(i, k) = spd(i, k) / nn(i, k);
        } else {
          u_n(i, k) = spd(i, k) / std::sqrt(nsq_neutral);
        }
        u_n(i, k) = fmax2(lambdaz_min, u_n(i, k));
        u_n(i, k) = fmin2(lambdaz_max, u_n(i, k));
        lambdaz(i, k) = frac_wl * (2.0 * pi * u_n(i, k));
        deltaz(i, k) = rho_levels(i, k + 1) - rho_levels(i, k);
        (void)beta_fix;
      }

  // Wave amplitude and stress up the column
  for (int k = 2; k <= levels - 1; ++k)
    for (int i = 1; i <= points; ++i)
      if (l_drag[i - 1]) {
        if (k >= ktop[i - 1] && tl(i, k) <= maxgwdlev) {
          acrit = 0.0;
          kl = k - 1;
          if ((wave_amp(i, kl) != 0.0) && (tau(i, kl) != 0.0)) {
            if ((nsq(i, k) <= nsq_neutral) || (spd(i, k) <= 0.0)) {
              tau(i, k) = 0.0;
            } else {
              dzl = tl(i, k) - rho_levels(i, k);
              dzu = rho_levels(i, k + 1) - tl(i, k);
              dzb = rho_levels(i, k + 1) - rho_levels(i, k);
              rhob = (dzu * rho(i, k) + dzl * rho(i, k + 1)) / dzb;
              dzl = tl(i, k - 1) - rho_levels(i, k - 1);
              dzu = rho_levels(i, k) - tl(i, k - 1);
              dzb = rho_levels(i, k) - rho_levels(i, k - 1);
              rhob_l = (dzu * rho(i, k - 1) + dzl * rho(i, k)) / dzb;
              amplow = rhob_l * nn(i, kl) * spd(i, kl);
              wave_amp(i, k) = wave_amp(i, kl) * std::sqrt(amplow / (rhob * spd(i, k) * nn(i, k)));
              acrit = fsat * (spd(i, k) / nn(i, k));
              if (wave_amp(i, k) > acrit) wave_amp(i, k) = acrit;
              tau(i, k) = tau(i, kl) * fipow(wave_amp(i, k) / wave_amp(i, kl), 2) *
                          (rhob * nn(i, k) * spd(i, k)) / (rhob_l * nn(i, kl) * spd(i, kl)) * (1.0 - nonhyd(i, k));
            }
          }
        }
      }

  // Vertical wavelength over which the stress divergence is spread
  if (l_smooth) {
    for (int k = 1; k <= levels - 1; ++k)
      for (int i = 1; i <= points; ++i)
        if (l_drag[i - 1]) {
          if (k >= ktop[i - 1] && tl(i, k) <= maxgwdlev) {
            kl = k - 1;
            if ((wave_amp(i, kl) != 0.0) && (tau(i, kl) != 0.0)) {
              if (tau(i, k) != tau(i, kl)) {
                l_cont[i - 1] = true;
                l_cont2[i - 1] = true;
                khigh(i, k) = levels - 1;
                klow(i, k) = 2;
                for (int kk = k; kk >= 1; --kk) {
                  if ((tl(i, kk) <= (tl(i, k) - 0.5 * lambdaz(i, k))) && (l_cont[i - 1])) {
                    klow(i, k) = kk;
                    l_cont[i - 1] = false;
                  }
                }
                for (int kk = k; kk <= levels; ++kk) {
                  if ((tl(i, kk) >= (tl(i, k) + 0.5 * lambdaz(i, k))) && (l_cont2[i - 1])) {
                    khigh(i, k) = kk;
                    l_cont2[i - 1] = false;
                  }
                }
                if (klow(i, k) <= ktop[i - 1]) {
                  klow(i, k) = 1;
                  lambdaz(i, k) = tl(i, khigh(i, k));
                } else {
                  lambdaz(i, k) = tl(i, khigh(i, k)) - tl(i, klow(i, k));
                }
              }
            }
          }
        }
  } else {
    for (int k = 1; k <= levels - 1; ++k)
      for (int i = 1; i <= points; ++i)
        if (l_drag[i - 1]) {
          if (k >= ktop[i - 1] && tl(i, k) <= maxgwdlev) {
            kl = k - 1;
            if ((wave_amp(i, kl) != 0.0) && (tau(i, kl) != 0.0)) {
              if (tau(i, k) != tau(i, kl)) {
                khigh(i, k) = k;
                klow(i, k) = k;
                lambdaz(i, k) = deltaz(i, k);
                if (k == ktop[i - 1]) {
                  klow(i, k) = 1;
                  lambdaz(i, k) = tl(i, k);
                }
              }
            }
          }
        }
  }

  // Wind increments from the stress divergence
  for (int k = 1; k <= levels - 1; ++k)
    for (int i = 1; i <= points; ++i)
      if (l_drag[i - 1]) {
        if (k >= ktop[i - 1] && tl(i, k) <= maxgwdlev) {
          kl = k - 1;
          if ((wave_amp(i, kl) != 0.0) && (tau(i, kl) != 0.0)) {
            if (tau(i, k) != tau(i, kl)) {
              ztemp = (tau(i, k) - tau(i, kl)) / lambdaz(i, k);
              uacc = ((ulow[i - 1] * pd1[i - 1] - vlow[i - 1] * pd2[i - 1]) * ztemp / pdmod[i - 1]) / modu[i - 1];
              vacc = ((vlow[i - 1] * pd1[i - 1] + ulow[i - 1] * pd2[i - 1]) * ztemp / pdmod[i - 1]) / modu[i - 1];
              rhoav = 0.0;
              if (klow(i, k) == 1) {
                rhoav = rho(i, 1) * tl(i, 1);
                for (int kk = 2; kk <= khigh(i, k); ++kk) rhoav = rhoav + rho(i, kk) * (tl(i, kk) - tl(i, kk - 1));
              } else {
                for (int kk = klow(i, k); kk <= khigh(i, k); ++kk)
                  rhoav = rhoav + rho(i, kk) * (tl(i, kk) - tl(i, kk - 1));
              }
              rhoav = rhoav / lambdaz(i, k);
              for (int kk = klow(i, k); kk <= khigh(i, k); ++kk) {
                dudt_gw(i, kk) = uacc / rhoav + dudt_gw(i, kk);
                dvdt_gw(i, kk) = vacc / rhoav + dvdt_gw(i, kk);
              }
            }
          }
        }
      }
  for (int k = 1; k <= levels - 1; ++k)
    for (int i = 1; i <= points; ++i) {
      dudt(i, k) = dudt(i, k) + dudt_gw(i, k);
      dvdt(i, k) = dvdt(i, k) + dvdt_gw(i, k);
    }

  if (l_gw_heating) {
    for (int k = 1; k <= levels - 1; ++k)
      for (int i = 1; i <= points; ++i) {
        dzb = tl(i, k) - rho_levels(i, k);
        dzu = rho_levels(i, k + 1) - tl(i, k);
        dzl = rho_levels(i, k + 1) - rho_levels(i, k);
        uhat = dzu * u(i, k) + dzb * u(i, k + 1);
        vhat = dzu * v(i, k) + dzb * v(i, k + 1);
        ududt = uhat * (dzu * dudt_gw(i, k) + dzb * dudt_gw(i, k + 1));
        vdvdt = vhat * (dzu * dvdt_gw(i, k) + dzb * dvdt_gw(i, k + 1));
        dtdt(i, k) = dtdt(i, k) - (ududt + vdvdt) / (cp * dzl * dzl);
      }
  }

  // Diagnostics
  if (du_dt_satn_on || du_dt_satn_p_on)
    for (int k = 1; k <= levels - 1; ++k)
      for (int i = 1; i <= points; ++i)
        if (l_drag[i - 1]) du_dt_satn[ix(i, k)] = dudt_gw(i, k);
  if (dv_dt_satn_on)
    for (int k = 1; k <= levels - 1; ++k)
      for (int i = 1; i <= points; ++i)
        if (l_drag[i - 1]) dv_dt_satn[ix(i, k)] = dvdt_gw(i, k);
  if (stress_ud_satn_on) {
    for (int k = levels - 1; k >= 0; --k)
      for (int i = 1; i <= points; ++i)
        if (l_drag[i - 1]) {
          if (k == 0) {
            dz = tl(i, k + 1);
          } else {
            dz = tl(i, k + 1) - tl(i, k);
          }
          local_xstress(i, k) = local_xstress(i, k + 1) - (dudt_gw(i, k + 1) * rho(i, k + 1) * dz);
        }
    for (int k = 0; k <= levels - 1; ++k)
      for (int i = 1; i <= points; ++i)
        if (l_drag[i - 1]) stress_ud_satn[ix0(i, k)] = local_xstress(i, k);
    for (int i = 1; i <= points; ++i) stress_ud_satn[ix0(i, levels)] = stress_ud_satn[ix0(i, levels - 1)];
  }
  if (stress_vd_satn_on) {
    for (int k = levels - 1; k >= 0; --k)
      for (int i = 1; i <= points; ++i)
        if (l_drag[i - 1]) {
          if (k == 0) {
            dz = tl(i, k + 1);
          } else {
            dz = tl(i, k + 1) - tl(i, k);
          }
          local_ystress(i, k) = local_ystress(i, k + 1) - (dvdt_gw(i, k + 1) * rho(i, k + 1) * dz);
        }
    for (int k = 0; k <= levels - 1; ++k)
      for (int i = 1; i <= points; ++i)
        if (l_drag[i - 1]) stress_vd_satn[ix0(i, k)] = local_ystress(i, k);
    for (int i = 1; i <= points; ++i) stress_vd_satn[ix0(i, levels)] = stress_vd_satn[ix0(i, levels - 1)];
  }
  if (nsq_s_d_on)
    for (int i = 1; i <= points; ++i) nsq_s_d[i - 1] = nlow[i - 1];
}

}  // namespace lfric::physics
