// Analytic states for idealised tests: ports of coord_transform_mod's xyz2llr
// and generate_global_gw_fields_mod (the DCMIP gravity-wave test on the
// sphere), shared by the gravity_wave and gungho_model apps.
#pragma once

#include <Kokkos_Core.hpp>

#include <cmath>

#include "infrastructure/constants.hpp"

namespace lfric::idealised {

// Port of xyz2llr: Cartesian position to longitude, latitude and radius.
KOKKOS_INLINE_FUNCTION void xyz2llr(const r_def x, const r_def y, const r_def z, r_def& longitude, r_def& latitude,
                                    r_def& radius) {
  const r_def tol = 10.0e-8;
  if (x == 0.0) {
    longitude = y >= 0.0 ? 0.5 * PI : -0.5 * PI;
  } else {
    longitude = Kokkos::atan(y / x);
    if (x < 0.0) longitude = y >= 0.0 ? longitude + PI : longitude - PI;
  }
  radius = Kokkos::sqrt(x * x + y * y);
  if (Kokkos::fabs(radius) < tol) {
    latitude = z > 0.0 ? 0.5 * PI : -0.5 * PI;
    longitude = 0.0;
  } else {
    latitude = Kokkos::atan(z / radius);
  }
  radius = Kokkos::sqrt(x * x + y * y + z * z);
}

// The namelist values the gravity-wave test state depends on.
struct GravityWaveTest {
  r_def surface_pressure, bvf_square, u0;         // initial_pressure, initial_temperature, initial_wind
  r_def pert_centre, pert_width_scaling;          // initial_temperature
  r_def gravity, cp, rd, p_zero, kappa;           // planet
  r_def scaling_factor, scaled_omega, scaled_radius;
  bool rotating;                                  // formulation
  // The constant-lapse-rate test (gungho_model's DCMIP 2.0.0 state) instead
  // of the gravity wave; theta_surf is its surface temperature.
  bool const_lapse_rate = false;
  r_def theta_surf = 0.0;
};

struct ReferenceState {
  r_def exner, theta, rho;
};

// Port of generate_global_gw_fields: the balanced background state at
// latitude lat (radians) and height z (m).
inline ReferenceState generate_global_gw_fields(const GravityWaveTest& t, const r_def lat, const r_def z) {
  const r_def T_EQUATOR = 300.0;
  const r_def p_equator = t.surface_pressure;
  const r_def bigG = t.gravity * t.gravity / (t.bvf_square * t.cp);
  r_def u00 = t.u0;
  if (t.rotating) u00 = u00 + 2.0 * t.scaled_omega * t.scaled_radius;
  const r_def exp_fac = u00 * (std::cos(2.0 * lat) - 1.0);
  const r_def tsurf =
      bigG + (T_EQUATOR - bigG) * std::exp(-(t.u0 * t.bvf_square / (4.0 * (t.gravity * t.gravity))) * exp_fac);
  const r_def psurf =
      p_equator * std::exp((t.u0 / (4.0 * bigG * t.rd)) * exp_fac) * std::pow(tsurf / T_EQUATOR, t.cp / t.rd);
  const r_def pressure =
      psurf * std::pow((bigG / tsurf) * std::exp(-t.bvf_square * z / t.gravity) + 1.0 - (bigG / tsurf), t.cp / t.rd);
  const r_def temperature =
      bigG * (1.0 - std::exp(t.bvf_square * z / t.gravity)) + tsurf * std::exp(t.bvf_square * z / t.gravity);
  ReferenceState s;
  s.rho = pressure / (t.rd * temperature);
  s.exner = std::pow(pressure / t.p_zero, t.kappa);
  s.theta = temperature / s.exner;
  return s;
}

// Port of generate_global_gw_pert: the potential-temperature perturbation.
inline r_def generate_global_gw_pert(const GravityWaveTest& t, const r_def lon, const r_def lat, const r_def z) {
  const r_def D = 625000.0, PHIC = 0.0, DELTA_THETA = 1.0, LZ = 10000.0;
  const r_def sin_tmp = std::sin(lat) * std::sin(PHIC);
  const r_def cos_tmp = std::cos(lat) * std::cos(PHIC);
  const r_def lambda_c = t.pert_centre / 180.0 * PI;
  const r_def r = t.scaled_radius * std::acos(sin_tmp + cos_tmp * std::cos(lon - lambda_c));
  const r_def D_scaled = t.pert_width_scaling * D / t.scaling_factor;
  const r_def shape_function = (D_scaled * D_scaled) / (D_scaled * D_scaled + r * r);
  return DELTA_THETA * shape_function * std::sin(PI * z / LZ);
}

// Port of reference_profile on the sphere: the gravity-wave or the
// constant-lapse-rate test.
inline ReferenceState reference_profile(const GravityWaveTest& t, const r_def xyz[3]) {
  r_def lon, lat, r;
  xyz2llr(xyz[0], xyz[1], xyz[2], lon, lat, r);
  const r_def z = r - t.scaled_radius;
  if (t.const_lapse_rate) {
    const r_def lapse_rate = 0.0065;
    const r_def temperature = t.theta_surf - lapse_rate * z;
    const r_def p = t.p_zero * std::pow(1.0 - lapse_rate / t.theta_surf * z, t.gravity / (t.rd * lapse_rate));
    ReferenceState s;
    s.exner = std::pow(p / t.p_zero, t.kappa);
    s.theta = temperature / s.exner;
    s.rho = p / (t.rd * temperature);
    return s;
  }
  return generate_global_gw_fields(t, lat, z);
}

// Port of analytic_temperature for the gravity-wave test on the sphere:
// potential temperature at a point.
inline r_def analytic_temperature(const GravityWaveTest& t, const r_def xyz[3]) {
  if (t.const_lapse_rate) return reference_profile(t, xyz).theta;  // no perturbation
  r_def lon, lat, radius;
  xyz2llr(xyz[0], xyz[1], xyz[2], lon, lat, radius);
  const r_def temperature = reference_profile(t, xyz).theta;
  return temperature + generate_global_gw_pert(t, lon, lat, radius - t.scaled_radius);
}

// Port of analytic_pressure for the gravity-wave test: Exner pressure.
inline r_def analytic_pressure(const GravityWaveTest& t, const r_def xyz[3]) { return reference_profile(t, xyz).exner; }

}  // namespace lfric::idealised
