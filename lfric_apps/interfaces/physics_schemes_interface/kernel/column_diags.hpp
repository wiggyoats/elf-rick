// Diagnostic kernels of physics_schemes_interface that work on one column, by hand: icao_heights_kernel_mod, tropopause_diags_kernel_mod,
// freeze_lev_kernel_mod (with the wet-bulb temperature of the UM's thetaw_mod), zenith_delay_kernel_mod, level_interp_mdi_kernel_mod (linear) and msat_kernel_mod.
// The Wtheta arrays point at the column's level 0, the W3 ones at its lowest layer.
#pragma once
#include <algorithm>
#include <cfloat>
#include <cmath>
#include <vector>

#include "science/physics_schemes/um/modules/conversions_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"

namespace lfric::physics {

inline constexpr double diag_rmdi = -32768.0 * 32768.0;

// icao_heights_kernel_code: the height in the ICAO standard atmosphere [kft] of a pressure [Pa].
inline double icao_height(double pressure, const double g_over_r) {
  constexpr double mtokft = 1.0 / (0.3048 * 1000.0), isa_lapse_ratel = 6.5e-03, isa_lapse_rateu = -1.0e-03, isa_press_bot = 101325.0,
                   isa_press_mid = 22632.0, isa_press_top = 5474.87, isa_temp_bot = 288.15, isa_temp_top = 216.65, gpm1 = 11000.0, gpm2 = 20000.0;
  const double zp1 = isa_lapse_ratel / g_over_r, zp2 = isa_lapse_rateu / g_over_r;
  // a safeguard against extremely large heights near the top of the atmosphere
  if (pressure >= 0.0 && pressure <= 1000.0) pressure = 1000.0;
  pressure = std::min(isa_press_bot, pressure);
  double height;
  if (pressure == diag_rmdi) {
    height = diag_rmdi;
  } else if (pressure > isa_press_mid) {  // up to 11,000 gpm
    pressure = pressure / isa_press_bot;
    pressure = 1.0 - std::pow(pressure, zp1);
    height = pressure * isa_temp_bot / isa_lapse_ratel;
  } else if (pressure > isa_press_top) {  // to 20,000 gpm
    pressure = pressure / isa_press_mid;
    pressure = -std::log(pressure);
    height = gpm1 + pressure * isa_temp_top / g_over_r;
  } else {
    pressure = pressure / isa_press_top;
    pressure = 1.0 - std::pow(pressure, zp2);
    height = gpm2 + pressure * isa_temp_top / isa_lapse_rateu;
  }
  return height != diag_rmdi ? height * mtokft : height;
}

struct Tropopause {
  double height, temperature, pressure;
};

// tropopause_diags_code: the lowest level from which the lapse rate stays below 2 K/km for 2 km, and the crossing of the lapse rates on its two sides.
inline Tropopause tropopause_diags(const int nlayers, const double* theta, const double* exner_in_wth, const double* height_wth, const double p_zero,
                                   const double kappa, const double g_over_r) {
  constexpr double lapse_trop = 0.002, dz_trop = 2000.0, heightcut_bot = 4500.0, heightcut_top = 32000.0, tempcut = 243.0, vsmall = 1.0e-6;
  std::vector<double> t_wth(static_cast<std::size_t>(nlayers) + 1, 0.0), lapse_rate(static_cast<std::size_t>(nlayers) + 1, 0.0);
  t_wth[1] = theta[1] * exner_in_wth[1];
  for (int k = 2; k <= nlayers; ++k) {
    t_wth[k] = theta[k] * exner_in_wth[k];
    lapse_rate[k] = (t_wth[k - 1] - t_wth[k]) / (height_wth[k] - height_wth[k - 1]);
  }
  int level = 0;
  for (int k = 3; k <= nlayers - 2 && level == 0; ++k) {
    if (!(height_wth[k] > heightcut_bot && height_wth[k] < heightcut_top && t_wth[k] < tempcut)) continue;
    if (!(lapse_rate[k + 1] < lapse_trop && lapse_rate[k] > 0.0)) continue;
    for (int kk = k + 1; kk <= nlayers; ++kk) {
      if (height_wth[kk] > heightcut_top) break;
      const double dz = height_wth[kk] - height_wth[k];
      if (dz >= dz_trop) {
        if ((t_wth[k] - t_wth[kk]) / dz < lapse_trop) level = k;
        break;
      }
    }
  }
  if (level == 0) return {diag_rmdi, diag_rmdi, diag_rmdi};

  const int k = level;
  const auto away_from_zero = [](const double x) { return std::fabs(x) < vsmall ? (x >= 0.0 ? vsmall : -vsmall) : x; };
  double lapselwr = lapse_rate[k];
  const double lapseupr = (t_wth[k + 1] - t_wth[k + 2]) / (height_wth[k + 2] - height_wth[k + 1]);
  const double delta_lapse = away_from_zero(lapselwr - lapseupr);
  Tropopause trop;
  trop.height = ((t_wth[k] + (lapselwr * height_wth[k])) - (t_wth[k + 1] + (lapseupr * height_wth[k + 1]))) / delta_lapse;
  if (trop.height < height_wth[k]) trop.height = height_wth[k];
  if (trop.height > height_wth[k + 1]) trop.height = height_wth[k + 1];
  trop.temperature = t_wth[k] - lapselwr * (trop.height - height_wth[k]);
  lapselwr = away_from_zero(lapselwr);
  const double press_at_k = p_zero * std::pow(exner_in_wth[k], 1.0 / kappa);
  trop.pressure = press_at_k * std::pow(trop.temperature / t_wth[k], g_over_r / lapselwr);
  return trop;
}

// thetaw (thetaw_mod) for one point with l_potential .false.: the wet-bulb temperature, by Newton's method.
// lfric_atm's build gives the UM's directories -fdefault-real-8, but not physics_diagnostics, where thetaw.F90 is: its constants written without a
// kind are single precision, and so is epsilon(0.0). (rmol, lc and zerodegc come from modules in double precision. UPSTREAM_ISSUES N73.)
inline double wet_bulb_temperature(const double t, const double q, const double pressure) {
  constexpr double l_coeff = 2.34e3, cp_v = 1850.0, cp_d = 1005.0, m_v = double(0.01801f), rstar = 8.314, r_v = rstar / m_v,
                   delta_tw_tol = double(0.005f);
  constexpr int loop_max = 10;
  double qs;
  qsat(&qs, &t, &pressure, 1);
  double tw = t;
  const double l = water_constants_mod::lc - l_coeff * (t - conversions_mod::zerodegc);
  const double cp_moist = (1.0 - q) * cp_d + q * cp_v;
  const double g_tw = l * q + cp_moist * t;
  for (int loop = 1; loop <= loop_max; ++loop) {
    const double g = l * qs + cp_moist * tw;
    const double dgbydt = l * l * qs / std::max(double(FLT_EPSILON), r_v * tw * tw) + cp_moist;
    const double delta_tw = (g_tw - g) / dgbydt;
    tw = tw + delta_tw;
    if (!(std::fabs(delta_tw) > delta_tw_tol)) break;
    qsat(&qs, &tw, &pressure, 1);
  }
  return tw;
}

// thetaw with l_potential .true.: the wet-bulb temperature taken along its saturated adiabat to 1000 hPa, in five steps of a fourth-order Runge-Kutta scheme.
inline double wet_bulb_potential_temperature(const double t, const double q, const double pressure) {
  constexpr double l_coeff = 2.34e3, cp_v = 1850.0, cp_d = 1005.0, m_v = double(0.01801f), m_d = double(0.02896f), rstar = 8.314, r_d = rstar / m_d,
                   r_v = rstar / m_v, p_1000mb = 1.0e5;
  constexpr int loop_rk = 5;
  const double cp_moist = (1.0 - q) * cp_d + q * cp_v;
  double tw = wet_bulb_temperature(t, q, pressure), p = pressure;
  const double delta_p = (p_1000mb - pressure) / loop_rk;
  const auto slope = [&]() {  // dT/dp along the saturated adiabat
    double qs;
    qsat(&qs, &tw, &p, 1);
    const double lh = water_constants_mod::lc - l_coeff * (tw - conversions_mod::zerodegc);
    return (lh * qs + r_d * tw) / (p * (cp_moist + lh * lh * qs / (r_v * tw * tw)));
  };
  for (int loop = 1; loop <= loop_rk; ++loop) {
    const double tw_0 = tw;
    const double a1 = delta_p * slope();
    p = p + delta_p * 0.5;
    tw = tw_0 + a1 * 0.5;
    double tw_1 = tw_0 + a1 / 6.0;
    const double a2 = delta_p * slope();
    tw = tw_0 + a2 * 0.5;
    tw_1 = tw_1 + a2 / 3.0;
    const double a3 = delta_p * slope();
    p = p + delta_p * 0.5;
    tw = tw_0 + a3;
    tw_1 = tw_1 + a3 / 3.0;
    const double a4 = delta_p * slope();
    tw = tw_1 + a4 / 6.0;
  }
  return tw;
}

// freeze_lev_code: the height of the wet-bulb freezing level. `freeze_lev` is left alone when the whole column is warmer.
inline void freeze_level(const int nlayers, const double* theta, const double* mv, const double* total_mass, const double* exner, const double* height,
                         const double p_zero, const double kappa, double& freeze_lev) {
  constexpr double lapse = 0.0065, zerodegc = conversions_mod::zerodegc;
  double below = 0.0;
  for (int k = 1; k <= nlayers; ++k) {
    const double tw = wet_bulb_temperature(theta[k] * exner[k], mv[k] / total_mass[k], p_zero * std::pow(exner[k], 1.0 / kappa));
    if (tw <= zerodegc) {
      if (k == 1) {
        const double dz = (tw - zerodegc) / lapse;
        freeze_lev = std::max(height[k] + dz, 0.0);
      } else {
        const double frac = (zerodegc - below) / (tw - below);
        freeze_lev = height[k] * frac + height[k - 1] * (1.0 - frac);
      }
      return;
    }
    below = tw;
  }
}

// zenith_delay_code: the delay [m] of a radio signal from the zenith.
inline double zenith_delay(const int nlayers, const double* exner_w3, const double* exner_wth, const double* mr_v, const double* total_mass,
                           const double* height_w3, const double* height_wth, const double p_zero, const double recip_kappa, const double r,
                           const double g, const double grcp, const double c_virtual, const double repsilon) {
  constexpr double nalpha = 77.6, nbeta = 3.73e5;
  double p_theta = p_zero * std::pow(exner_wth[nlayers], recip_kappa);
  double zen = 1.0e-6 * nalpha / 100.0 * r * (p_theta / g);
  double refrac = 0.0;
  for (int k = nlayers; k >= 1; --k) {
    const int krho = k - 1;
    const double h_rho_kp1 = k == nlayers ? 2.0 * height_wth[k] - height_w3[krho] : height_w3[krho + 1];
    const double exner_rho_kp1 = k == nlayers ? 2.0 * exner_wth[k] - exner_w3[krho] : exner_w3[krho + 1];
    double temp1 = grcp * (h_rho_kp1 - height_w3[krho]);
    double temp2 = exner_w3[krho] - exner_rho_kp1;
    const double tv = exner_wth[k] * temp1 / temp2;
    const double q = mr_v[k] / total_mass[k];
    p_theta = p_zero * std::pow(exner_wth[k], recip_kappa);
    const double t = tv / (1.0 + c_virtual * q);
    temp1 = 0.01 * nbeta * p_theta * q;
    temp2 = t * t * (repsilon + (1.0 - repsilon) * q);
    const double nwet = temp1 / temp2;
    const double ndry = 0.01 * nalpha * p_theta / t;
    const double refrac_kp1 = refrac;
    refrac = ndry + nwet;
    if (k == nlayers) continue;
    const double c = std::log(refrac_kp1 / refrac) / (height_wth[k] - height_wth[k + 1]);
    zen = zen + (-1.0e-6 * refrac * std::exp(c * height_wth[k]) * (std::exp(-1.0 * c * height_wth[k + 1]) - std::exp(-1.0 * c * height_wth[k])) / c);
  }
  return zen;
}

// level_interp_mdi_code with linear interpolation, one target level, of a W3 field; coord: its coordinate, increasing upwards.
inline double level_interp_linear(const int nlayers, const double* data, const double* coord, const double target) {
  const int top_df = nlayers - 1;
  int below = -1;
  if (target <= coord[top_df])
    for (int k = 0; k <= top_df - 1; ++k)
      if (coord[k] <= target) below = k;
  if (below == -1) return diag_rmdi;
  return ((target - coord[below]) * data[below + 1] - (target - coord[below + 1]) * data[below]) / (coord[below + 1] - coord[below]);
}

}  // namespace lfric::physics
