// screen_tq (JULES jules/science/surface/screen_tq_jls.f90), sea points, decoupled_trans diagnostic.
#include "physics/jules/screen_tq_jls.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

#include "physics/fortran.hpp"
#include "physics/jules/modules/csigma_mod.hpp"
#include "physics/jules/modules/jules_surface_mod.hpp"
#include "physics/jules/modules/theta_field_sizes_mod.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"
#include "physics/um/modules/timestep_mod.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics {

void screen_tq(int land_pts, int nsurft, V2<double> flandg, strnewsfdiag& sf_diag, V2<double> chr1p5m_sice,
               V2<double> pstar, V2<double> qw_1, V2<double> tl_1, V2<double> tstar_ssi, V2<double> z0hssi,
               V2<double> z0mssi, V2<double> z1, V2<double> tstar_ssi_old, double co2_mmr, V2<double> f3_at_p,
               V2<double> ustargbm, V2<double> rho1, V2<double> tscrndcl_ssi, V2<double> tstbtrans,
               bool l_mr_physics, ScreenTqLand* L) {
  using csigma::sbcon;
  using jules_surface_mod::z_obs_tq;
  using planet_constants_mod::cp;
  using planet_constants_mod::g;
  using planet_constants_mod::grcp;
  using timestep_mod::timestep;
  (void)nsurft;
  constexpr double rmdi = -32768.0 * 32768.0;
  constexpr double cc_c[6] = {1.25363, 1.56663, 0.763231, 0.115082, 0.00789067, 0.000204645};
  constexpr double cc_h[6] = {-2.32590, -0.832639, 0.0498829, 0.0164081, 0.00148810, 5.06995e-05};
  constexpr double cc_h_large = 0.06376, t0_rfit = 288.15, dt_rfit = 15.0, pl0_h2o_rfit = 0.657638,
                   pl1_h2o_rfit = 0.126593, pl0_co2_rfit = 0.349957, pl1_co2_rfit = 0.135816,
                   t_scale_h2o_rfit = 0.015, t_scale_co2_rfit = 0.02;
  constexpr double epsilon_ks = 2.220446049250313e-16;  // EPSILON(ks)
  const int ni = theta_field_sizes::t_i_length, nj = theta_field_sizes::t_j_length;
  if (land_pts > 0 && !L) throw std::runtime_error("screen_tq: land points not ported");
  if (jules_surface_mod::iscrntdiag != jules_surface_mod::ip_scrndecpl2)
    throw std::runtime_error("screen_tq: iscrntdiag other than decoupled_trans not ported");
  if (!l_mr_physics) throw std::runtime_error("screen_tq: l_mr_physics = .false. not ported");
  auto ix = [&](int i, int j) { return (i - 1) + (j - 1) * ni; };

  // Saturated specific humidity (mixing ratio, l_mr_physics) over sea and sea-ice
  std::vector<double> qs(ni * nj), q1p5m_ssi(ni * nj);
  qsat_mix(qs.data(), &tstar_ssi(1, 1), &pstar(1, 1), ni * nj);

  // Diagnose local humidity at 1.5 m over sea and sea-ice
  for (int j = 1; j <= nj; ++j)
    for (int i = 1; i <= ni; ++i) {
      q1p5m_ssi[ix(i, j)] = 0.0;
      if (flandg(i, j) < 1.0) {
        const double cer1p5m = chr1p5m_sice(i, j) - 1.0;
        q1p5m_ssi[ix(i, j)] = (qw_1(i, j) + cer1p5m * (qw_1(i, j) - qs[ix(i, j)]));
      }
      if (sf_diag.l_screen_store) {
        sf_diag.q1p5m_ssi(i, j) = q1p5m_ssi[ix(i, j)];
        sf_diag.q1p5m(i, j) = flandg(i, j) < 1.0 ? (1.0 - flandg(i, j)) * q1p5m_ssi[ix(i, j)] : 0.0;
      }
    }

  // Screen-level temperature over sea and sea-ice using the standard interpolation
  std::vector<double> t1p5m_ssi(ni * nj);
  for (int j = 1; j <= nj; ++j)
    for (int i = 1; i <= ni; ++i) {
      t1p5m_ssi[ix(i, j)] = 0.0;
      if (flandg(i, j) < 1.0) {
        t1p5m_ssi[ix(i, j)] = tstar_ssi(i, j) - grcp * z_obs_tq +
                              chr1p5m_sice(i, j) *
                                  (tl_1(i, j) - tstar_ssi(i, j) + grcp * (z1(i, j) + z0mssi(i, j) - z0hssi(i, j)));
      }
      if (sf_diag.l_screen_store) {
        sf_diag.t1p5m_ssi(i, j) = t1p5m_ssi[ix(i, j)];
        sf_diag.t1p5m(i, j) = flandg(i, j) < 1.0 ? (1.0 - flandg(i, j)) * t1p5m_ssi[ix(i, j)] : 0.0;
      }
    }

  // Land tiles: humidity and temperature at 1.5 m
  std::vector<double> q1p5m_surft(std::max(land_pts, 1) * nsurft, 0.0), t1p5m_surft(std::max(land_pts, 1) * nsurft, 0.0),
      t1p5m0_surft(std::max(land_pts, 1) * nsurft, 0.0);
  auto lx = [&](int l, int n) { return (l - 1) + (n - 1) * land_pts; };
  std::vector<int> i_ind(std::max(land_pts, 1)), j_ind(std::max(land_pts, 1));
  if (land_pts > 0) {
    std::vector<double> pstar_land(land_pts), qs_surft(land_pts);
    for (int l = 1; l <= land_pts; ++l) {
      j_ind[l - 1] = (L->land_index(l) - 1) / ni + 1;
      i_ind[l - 1] = L->land_index(l) - (j_ind[l - 1] - 1) * ni;
      pstar_land[l - 1] = pstar(i_ind[l - 1], j_ind[l - 1]);
    }
    for (int n = 1; n <= nsurft; ++n) {
      qsat_mix(qs_surft.data(), &L->tstar_surft(1, n), pstar_land.data(), land_pts);
      for (int k = 1; k <= L->surft_pts(n); ++k) {
        const int l = L->surft_index(k, n);
        const int i = i_ind[l - 1], j = j_ind[l - 1];
        const double cer1p5m = L->resft(l, n) * (L->chr1p5m(l, n) - 1.0);
        q1p5m_surft[lx(l, n)] = qw_1(i, j) + cer1p5m * (qw_1(i, j) - qs_surft[l - 1]);
      }
    }
    if (sf_diag.l_screen_store)
      for (int n = 1; n <= nsurft; ++n)
        for (int k = 1; k <= L->surft_pts(n); ++k) {
          const int l = L->surft_index(k, n);
          sf_diag.q1p5m_surft(l, n) = q1p5m_surft[lx(l, n)];
          sf_diag.q1p5m(i_ind[l - 1], j_ind[l - 1]) =
              sf_diag.q1p5m(i_ind[l - 1], j_ind[l - 1]) +
              flandg(i_ind[l - 1], j_ind[l - 1]) * L->tile_frac(l, n) * q1p5m_surft[lx(l, n)];
        }
    for (int n = 1; n <= nsurft; ++n)
      for (int k = 1; k <= L->surft_pts(n); ++k) {
        const int l = L->surft_index(k, n);
        const int i = i_ind[l - 1], j = j_ind[l - 1];
        t1p5m_surft[lx(l, n)] =
            L->tstar_surft(l, n) - grcp * z_obs_tq +
            L->chr1p5m(l, n) * (tl_1(i, j) - L->tstar_surft(l, n) + grcp * (z1(i, j) + L->z0m_surft(l, n) - L->z0h_surft(l, n)));
        t1p5m0_surft[lx(l, n)] = t1p5m_surft[lx(l, n)];
      }
    if (sf_diag.l_screen_store)
      for (int n = 1; n <= nsurft; ++n)
        for (int k = 1; k <= L->surft_pts(n); ++k) {
          const int l = L->surft_index(k, n);
          sf_diag.t1p5m_surft(l, n) = t1p5m_surft[lx(l, n)];
          sf_diag.t1p5m(i_ind[l - 1], j_ind[l - 1]) =
              sf_diag.t1p5m(i_ind[l - 1], j_ind[l - 1]) +
              flandg(i_ind[l - 1], j_ind[l - 1]) * L->tile_frac(l, n) * t1p5m_surft[lx(l, n)];
        }
  }

  // Decoupled diagnosis with transitional effects: grid-box mean surface temperatures
  std::vector<double> tstargbm(ni * nj);
  std::vector<char> ldcldiag(ni * nj);
  for (int j = 1; j <= nj; ++j)
    for (int i = 1; i <= ni; ++i) {
      if (flandg(i, j) < 1.0) tstargbm[ix(i, j)] = (1.0 - flandg(i, j)) * tstar_ssi(i, j);
      else tstargbm[ix(i, j)] = 0.0;
    }
  if (land_pts > 0)
    for (int n = 1; n <= nsurft; ++n)
      for (int k = 1; k <= L->surft_pts(n); ++k) {
        const int l = L->surft_index(k, n);
        const int i = i_ind[l - 1], j = j_ind[l - 1];
        tstargbm[ix(i, j)] = tstargbm[ix(i, j)] + flandg(i, j) * L->tile_frac(l, n) * L->tstar_surft(l, n);
      }

  for (int j = 1; j <= nj; ++j)
    for (int i = 1; i <= ni; ++i) {
      // The test for missing data is designed to allow for last-bit differences.
      if (std::fabs(tstbtrans(i, j) - rmdi) < 0.01 * std::fabs(rmdi)) {
        // The point must have been unstable on the last time-step. If it has just become stable
        // the decoupled diagnosis must be initialized from the standard diagnostic.
        ldcldiag[ix(i, j)] = 0;
        if (tstargbm[ix(i, j)] < tl_1(i, j) + grcp * z1(i, j)) tstbtrans(i, j) = 0.0;
      } else {
        // The point was stable last time: check for a transition to unstable stratification.
        if (tstargbm[ix(i, j)] >= tl_1(i, j) + grcp * z1(i, j)) {
          tstbtrans(i, j) = rmdi;
          ldcldiag[ix(i, j)] = 0;
        } else {
          ldcldiag[ix(i, j)] = 1;
          tstbtrans(i, j) = tstbtrans(i, j) + timestep;
        }
      }
      // The 1.5 m temperature is recalculated where the decoupled diagnosis is applied
      if (ldcldiag[ix(i, j)] && sf_diag.l_screen_store) sf_diag.t1p5m(i, j) = 0.0;

      // Initialize the decoupled temperature where the time since the transition is positive
      if (tstbtrans(i, j) >= 0.0 && flandg(i, j) < 1.0 && !ldcldiag[ix(i, j)])
        tscrndcl_ssi(i, j) = t1p5m_ssi[ix(i, j)];
    }

  if (land_pts > 0)
    for (int n = 1; n <= nsurft; ++n)
      for (int k = 1; k <= L->surft_pts(n); ++k) {
        const int l = L->surft_index(k, n);
        const int i = i_ind[l - 1], j = j_ind[l - 1];
        if (tstbtrans(i, j) >= 0.0 && !ldcldiag[ix(i, j)]) L->tscrndcl_surft(l, n) = t1p5m_surft[lx(l, n)];
      }

  // Calculate the radiative temperatures at valid points (sea and sea-ice)
  for (int j = 1; j <= nj; ++j)
    for (int i = 1; i <= ni; ++i) {
      if (ldcldiag[ix(i, j)] && flandg(i, j) < 1.0) {
        // Integrated paths of water vapour and CO2 between the surface and the screen level.
        double WaterPath = rho1(i, j) * z_obs_tq * (qs[ix(i, j)] + 0.5 * (qw_1(i, j) - qs[ix(i, j)]) * (z_obs_tq / z1(i, j)));
        double QScrn = q1p5m_ssi[ix(i, j)];
        // l_co2_interactive is .false.
        double CO2Path = rho1(i, j) * co2_mmr * z_obs_tq;
        double CO2Scrn = co2_mmr;

        // Contribution of cooling to the surface due to water vapour.
        double lp, tx;
        if (WaterPath < 0.04) {
          lp = std::log(fmax2(1.0e-05, WaterPath));
          lp = std::exp(cc_h[0] + lp * (cc_h[1] + lp * (cc_h[2] + lp * (cc_h[3] + lp * (cc_h[4] + lp * cc_h[5])))));
        } else {
          lp = cc_h_large / WaterPath;
        }
        tx = (tstar_ssi(i, j) - t0_rfit) / dt_rfit;
        double ks = QScrn * lp * (1.0 + t_scale_h2o_rfit * tx) * (pl0_h2o_rfit + pl1_h2o_rfit * tx);

        // Contribution of cooling to the surface due to carbon dioxide.
        lp = std::log(CO2Path);
        lp = cc_c[0] + lp * (cc_c[1] + lp * (cc_c[2] + lp * (cc_c[3] + lp * (cc_c[4] + lp * cc_c[5]))));
        tx = (tstar_ssi(i, j) - t0_rfit) / dt_rfit;
        ks = ks + CO2Scrn * std::exp(lp) * (1.0 - t_scale_co2_rfit * tx) * (pl0_co2_rfit - pl1_co2_rfit * tx);

        // Limit on ks in case range of it is exceeded.
        ks = fmax2(4.0 * sbcon * fipow(tstar_ssi(i, j), 3) * ks / cp, epsilon_ks);
        // ks now holds K such that dT/dt = -K(T - T_surf)

        // Impact of radiative cooling through the current timestep on the decoupled screen temperature.
        const double exks = std::exp(-ks * timestep);
        const double TRadCool = tstar_ssi(i, j) + (tscrndcl_ssi(i, j) - tstar_ssi_old(i, j)) * exks -
                                (tstar_ssi(i, j) - tstar_ssi_old(i, j)) * (1.0 - exks) / (ks * timestep);

        // Adjustment of the radiatively cooled decoupled temperature towards that implied by
        // standard similarity theory.
        const double tRotational_Inv = 0.4 * std::fabs(f3_at_p(i, j));

        const double ThDot = (tstar_ssi(i, j) - tstar_ssi_old(i, j)) / timestep;
        const double LTrans2 = (fipow(ustargbm(i, j), 3) / ((g / tstar_ssi(i, j)) * (1.0e-08 + std::fabs(ThDot)))) *
                               fipow(std::log(1.0 + z_obs_tq / z0mssi(i, j)) / std::log(1.0 + z_obs_tq / 0.05), 2);

        const double WeightDcl =
            std::exp(-timestep * tstbtrans(i, j) * fipow(tRotational_Inv, 2)) * 1.0 /
            (1.0 + fmin2(0.2 * ustargbm(i, j) * timestep / z_obs_tq, LTrans2 / fipow(z_obs_tq, 2)) * (timestep / 300.0));

        // Interpolate between the value obtained from surface similarity theory and the radiative
        // temperature, provided that the radiative temperature is higher than the M-O value.
        t1p5m_ssi[ix(i, j)] = t1p5m_ssi[ix(i, j)] + WeightDcl * fmax2(0.0, (TRadCool - t1p5m_ssi[ix(i, j)]));
        // Set the decoupled temperature to the newly diagnosed screen temperature.
        tscrndcl_ssi(i, j) = t1p5m_ssi[ix(i, j)];
        if (sf_diag.l_screen_store) {
          sf_diag.t1p5m_ssi(i, j) = t1p5m_ssi[ix(i, j)];
          sf_diag.t1p5m(i, j) = (1.0 - flandg(i, j)) * t1p5m_ssi[ix(i, j)];
        }
        // (epsilon_ssi, the air-surface-decoupled humidity factor, is only used for the sf_diag humidities)
      }
    }

  // Land tiles: decoupled screen temperature
  if (land_pts > 0) {
    std::vector<double> pstar_land(land_pts), qs_surft(land_pts);
    for (int l = 1; l <= land_pts; ++l) pstar_land[l - 1] = pstar(i_ind[l - 1], j_ind[l - 1]);
    for (int n = 1; n <= nsurft; ++n) {
      qsat_mix(qs_surft.data(), &L->tstar_surft(1, n), pstar_land.data(), land_pts);
      for (int k = 1; k <= L->surft_pts(n); ++k) {
        const int l = L->surft_index(k, n);
        const int i = i_ind[l - 1], j = j_ind[l - 1];
        if (ldcldiag[ix(i, j)]) {
          double WaterPath = rho1(i, j) * z_obs_tq * (qs_surft[l - 1] + 0.5 * (qw_1(i, j) - qs_surft[l - 1]) * (z_obs_tq / z1(i, j)));
          double QScrn = q1p5m_surft[lx(l, n)];
          double CO2Path = rho1(i, j) * co2_mmr * z_obs_tq;
          double CO2Scrn = co2_mmr;
          double lp, tx;
          if (WaterPath < 0.04) {
            lp = std::log(fmax2(1.0e-05, WaterPath));
            lp = std::exp(cc_h[0] + lp * (cc_h[1] + lp * (cc_h[2] + lp * (cc_h[3] + lp * (cc_h[4] + lp * cc_h[5])))));
          } else {
            lp = cc_h_large / WaterPath;
          }
          tx = (L->tstar_surft(l, n) - t0_rfit) / dt_rfit;
          double ks = QScrn * lp * (1.0 + t_scale_h2o_rfit * tx) * (pl0_h2o_rfit + pl1_h2o_rfit * tx);
          lp = std::log(CO2Path);
          lp = cc_c[0] + lp * (cc_c[1] + lp * (cc_c[2] + lp * (cc_c[3] + lp * (cc_c[4] + lp * cc_c[5]))));
          tx = (L->tstar_surft(l, n) - t0_rfit) / dt_rfit;
          ks = ks + CO2Scrn * std::exp(lp) * (1.0 - t_scale_co2_rfit * tx) * (pl0_co2_rfit - pl1_co2_rfit * tx);
          ks = fmax2(4.0 * sbcon * fipow(L->tstar_surft(l, n), 3) * ks / cp, epsilon_ks);
          const double exks = std::exp(-ks * timestep);
          const double TRadCool = L->tstar_surft(l, n) + (L->tscrndcl_surft(l, n) - L->tstar_surft_old(l, n)) * exks -
                                  (L->tstar_surft(l, n) - L->tstar_surft_old(l, n)) * (1.0 - exks) / (ks * timestep);
          const double tRotational_Inv = 0.4 * std::fabs(f3_at_p(i, j));
          const double ThDot = (L->tstar_surft(l, n) - L->tstar_surft_old(l, n)) / timestep;
          const double LTrans2 =
              (fipow(ustargbm(i, j), 3) / ((g / L->tstar_surft(l, n)) * (1.0e-08 + std::fabs(ThDot)))) *
              fipow(std::log(1.0 + z_obs_tq / L->z0m_surft(l, n)) / std::log(1.0 + z_obs_tq / 0.05), 2);
          const double WeightDcl =
              std::exp(-timestep * tstbtrans(i, j) * fipow(tRotational_Inv, 2)) * 1.0 /
              (1.0 + fmin2(0.2 * ustargbm(i, j) * timestep / z_obs_tq, LTrans2 / fipow(z_obs_tq, 2)) * (timestep / 300.0));
          t1p5m_surft[lx(l, n)] = t1p5m_surft[lx(l, n)] + WeightDcl * fmax2(0.0, (TRadCool - t1p5m_surft[lx(l, n)]));
          L->tscrndcl_surft(l, n) = t1p5m_surft[lx(l, n)];
          if (sf_diag.l_screen_store) sf_diag.t1p5m_surft(l, n) = t1p5m_surft[lx(l, n)];
        }
      }
    }
    // Land contribution to the grid-box mean at the decoupled points
    if (sf_diag.l_screen_store)
      for (int n = 1; n <= nsurft; ++n)
        for (int k = 1; k <= L->surft_pts(n); ++k) {
          const int l = L->surft_index(k, n);
          const int i = i_ind[l - 1], j = j_ind[l - 1];
          if (ldcldiag[ix(i, j)])
            sf_diag.t1p5m(i, j) = sf_diag.t1p5m(i, j) + flandg(i, j) * L->tile_frac(l, n) * t1p5m_surft[lx(l, n)];
        }
  }
}

}  // namespace lfric::physics
