// Analytic states for idealised tests: ports of coord_transform_mod's xyz2llr
// and generate_global_gw_fields_mod (the DCMIP gravity-wave test on the
// sphere), shared by the gravity_wave and gungho_model apps.
#pragma once

#include <Kokkos_Core.hpp>

#include <cmath>

#include "infrastructure/constants.hpp"
#include "infrastructure/device_libm.hpp"

namespace lfric::idealised {

// Port of xyz2llr: Cartesian position to longitude, latitude and radius.
KOKKOS_INLINE_FUNCTION void xyz2llr(const r_def x, const r_def y, const r_def z, r_def& longitude, r_def& latitude,
                                    r_def& radius) {
  const r_def tol = 10.0e-8;
  if (x == 0.0) {
    longitude = y >= 0.0 ? 0.5 * PI : -0.5 * PI;
  } else {
    longitude = lfric::dlibm::atan(y / x);
    if (x < 0.0) longitude = y >= 0.0 ? longitude + PI : longitude - PI;
  }
  radius = Kokkos::sqrt(x * x + y * y);
  if (Kokkos::fabs(radius) < tol) {
    latitude = z > 0.0 ? 0.5 * PI : -0.5 * PI;
    longitude = 0.0;
  } else {
    latitude = lfric::dlibm::atan(z / radius);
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
  // The deep baroclinic wave (Ullrich et al.) instead, in a shallow or deep
  // atmosphere.
  bool deep_baroclinic = false, shallow = true;
  bool baroclinic_perturbed = false;  // initial wind 'deep_baroclinic_perturbed'
  // Staniforth and White's solid-body rotation ('solid_body_rotation_alt'),
  // with &initial_wind's u0, sbr_angle_lat and sbr_angle_lon.
  bool sbr_alt = false;
  bool isothermal = false;  // test 'isot_atm': isothermal at theta_surf
  bool planar = false;      // a planar (Cartesian) domain: chi is x, y, z
  bool isot_cold = false;   // test 'isot_cold_atm' (planar only)
  bool cold_bubble_x = false;  // test 'cold_bubble_x' (Straka's density current; planar only)
  bool bryan_fritsch = false;  // test 'bryan_fritsch' (Bryan and Fritsch 2002; planar only)
  bool grabowski_clark = false;  // test 'grabowski_clark' (Grabowski and Clark 1991; planar only)
  bool warm_bubble = false;      // test 'warm_bubble' (Robert's 2D bubble; planar only)
  bool warm_bubble_3d = false;   // test 'warm_bubble_3d' (Kelly and Giraldo's 3D bubble; planar only)
  r_def sbr_u0 = 0.0, sbr_angle_lat = 0.0, sbr_angle_lon = 0.0;
};

// Port of analytic_temperature for test_solid_body_rotation_alt: potential
// temperature at longitude lon, latitude lat and radius r.
KOKKOS_INLINE_FUNCTION r_def sbr_alt_temperature(const GravityWaveTest& t, const r_def lon, const r_def lat, const r_def radius) {
  const r_def t0 = 280.0;
  const r_def r_on_a = t.shallow ? 1.0 : radius / t.scaled_radius;
  const r_def s = r_on_a * (lfric::dlibm::cos(lat) * lfric::dlibm::cos(t.sbr_angle_lat * PI) +
                            lfric::dlibm::sin(lat) * lfric::dlibm::sin(t.sbr_angle_lat * PI) * lfric::dlibm::sin(lon));
  const r_def u00 = t.sbr_u0 * (t.sbr_u0 + 2.0 * t.scaled_omega * t.scaled_radius) / (t0 * t.rd);
  const r_def f_sb = 0.5 * u00 * (s * s);
  return t0 * lfric::dlibm::exp(t.gravity * (radius - t.scaled_radius) / (t.cp * t0 * r_on_a)) * lfric::dlibm::exp(-t.kappa * f_sb);
}

// Port of analytic_wind for profile_solid_body_rotation_alt (and, with
// unit_scale, profile_dcmip301): the eastward and northward wind of a
// rotated-pole solid-body rotation (Staniforth and White 2007).
KOKKOS_INLINE_FUNCTION void sbr_alt_wind(const GravityWaveTest& t, const r_def lon, const r_def lat, const r_def radius, r_def& u,
                         r_def& v, const bool unit_scale = false) {
  const r_def r_on_a = (unit_scale || t.shallow) ? 1.0 : radius / t.scaled_radius;
  const r_def lat_pole = PI / 2.0 - t.sbr_angle_lat * PI;
  const r_def lon_pole = PI / 2.0 + t.sbr_angle_lon * PI;
  u = r_on_a * t.sbr_u0 *
      (lfric::dlibm::sin(lat_pole) * lfric::dlibm::cos(lat) - lfric::dlibm::cos(lat_pole) * lfric::dlibm::cos(lon - lon_pole) * lfric::dlibm::sin(lat));
  v = r_on_a * t.sbr_u0 * lfric::dlibm::cos(lat_pole) * lfric::dlibm::sin(lon - lon_pole);
}

// x**y with a real exponent, as gfortran evaluates it: a call to libm's pow.
// (GCC folds pow(x, 2.0) into x*x, and glibc's pow is not always exactly
// x*x; the volatile exponent stops the fold.)
KOKKOS_INLINE_FUNCTION r_def fortran_real_pow(const r_def x, const r_def y) {
  volatile r_def e = y;
  return lfric::dlibm::pow(x, static_cast<r_def>(e));
}

// The state deep_baroclinic_wave returns.
struct BaroclinicState {
  r_def exner, theta, rho, u, v, w, mr_v;
};

// Port of deep_baroclinic_wave (deep_baroclinic_wave_mod, steady profile) at
// longitude, latitude (radians) and height z (m). Integer powers are written
// as gfortran -Og evaluates them (libgcc's repeated squaring: x^5 = x (x^2 x^2)),
// real powers through pow.
// Port of evaluate_streamfunction (deep_baroclinic_wave_mod): the stream
// function of the wind perturbation.
KOKKOS_INLINE_FUNCTION r_def baroclinic_streamfunction(const r_def lon, const r_def lat, const r_def z) {
  const r_def pertu0 = 0.5, pertr = 1.0 / 6.0, pertlon = PI / 9.0, pertlat = 2.0 * PI / 9.0, pertz = 15000.0;
  const r_def greatcircler =
      1.0 / pertr * lfric::dlibm::acos(lfric::dlibm::sin(pertlat) * lfric::dlibm::sin(lat) + lfric::dlibm::cos(pertlat) * lfric::dlibm::cos(lat) * lfric::dlibm::cos(lon - pertlon));
  r_def perttaper = 0.0;
  if (z < pertz) {
    const r_def z2 = z * z, z3 = z * z2;  // z**2, z**3 as gfortran evaluates them
    perttaper = 1.0 - 3.0 * z2 / (pertz * pertz) + 2.0 * z3 / (pertz * pertz * pertz);
  }
  r_def cospert = 0.0;
  if (greatcircler <= 1.0) cospert = lfric::dlibm::cos(0.5 * PI * greatcircler);
  const r_def c2 = cospert * cospert;
  return -pertu0 * pertr * perttaper * (c2 * c2);
}

KOKKOS_INLINE_FUNCTION BaroclinicState deep_baroclinic_wave(const GravityWaveTest& t, const r_def lon, const r_def lat, const r_def z) {
  constexpr r_def T0E = 310.0, T0P = 240.0, B = 2.0, KK = 3.0, lapse = 0.005;
  const r_def T0 = 0.5 * (T0E + T0P);
  const r_def constA = 1.0 / lapse;
  const r_def constB = (T0 - T0P) / (T0 * T0P);
  const r_def constC = 0.5 * (KK + 2.0) * (T0E - T0P) / (T0E * T0P);
  const r_def constH = t.rd * T0 / t.gravity;
  const r_def scaledZ = z / (B * constH);
  const r_def sz2 = scaledZ * scaledZ;
  const r_def tau1 = constA * lapse / T0 * lfric::dlibm::exp(lapse * z / T0) + constB * (1.0 - 2.0 * sz2) * lfric::dlibm::exp(-sz2);
  const r_def tau2 = constC * (1.0 - 2.0 * sz2) * lfric::dlibm::exp(-sz2);
  const r_def inttau1 = constA * (lfric::dlibm::exp(lapse * z / T0) - 1.0) + constB * z * lfric::dlibm::exp(-sz2);
  const r_def inttau2 = constC * z * lfric::dlibm::exp(-sz2);
  const r_def rratio = t.shallow ? 1.0 : (z + t.scaled_radius) / t.scaled_radius;
  const r_def x = rratio * lfric::dlibm::cos(lat), x2 = x * x, x4 = x2 * x2;
  const r_def x3 = x * x2, x5 = x * x4;
  const r_def inttermT = x3 - KK / (KK + 2.0) * x5;
  const r_def temp = 1.0 / (rratio * rratio * (tau1 - tau2 * inttermT));
  const r_def p = t.p_zero * lfric::dlibm::exp(-t.gravity / t.rd * (inttau1 - inttau2 * inttermT));
  BaroclinicState s;
  s.rho = p / (t.rd * temp);
  s.exner = lfric::dlibm::pow(p / t.p_zero, t.kappa);
  s.theta = temp / s.exner;
  const r_def inttermU = x2 - x4;
  const r_def bigU = t.gravity / t.scaled_radius * KK * inttau2 * inttermU * temp;
  const r_def rcoslat = t.shallow ? t.scaled_radius * lfric::dlibm::cos(lat) : (z + t.scaled_radius) * lfric::dlibm::cos(lat);
  const r_def omegarcoslat = t.scaled_omega * rcoslat;
  s.u = -omegarcoslat + std::sqrt(omegarcoslat * omegarcoslat + rcoslat * bigU);
  s.v = 0.0;
  s.w = 0.0;
  if (t.baroclinic_perturbed) {
    const r_def dxepsilon = 1.0e-5;
    s.u = s.u - 1.0 / (2.0 * dxepsilon) *
                    (baroclinic_streamfunction(lon, lat + dxepsilon, z) - baroclinic_streamfunction(lon, lat - dxepsilon, z));
    s.v = s.v + 1.0 / (2.0 * dxepsilon * lfric::dlibm::cos(lat)) *
                    (baroclinic_streamfunction(lon + dxepsilon, lat, z) - baroclinic_streamfunction(lon - dxepsilon, lat, z));
  }
  const r_def eta = p / t.p_zero;
  r_def q;
  if (eta > 1.0e4 / t.p_zero) {
    q = 1.8e-2 * lfric::dlibm::exp(-fortran_real_pow(lat / (2.0 * PI / 9.0), 4.0)) *
        lfric::dlibm::exp(-fortran_real_pow((eta - 1.0) * t.p_zero / 340.0e2, 2.0));
  } else {
    q = 1.0e-12;
  }
  s.mr_v = q / (1.0 - q);
  return s;
}

struct ReferenceState {
  r_def exner, theta, rho;
};

// Port of generate_global_gw_fields: the balanced background state at
// latitude lat (radians) and height z (m).
KOKKOS_INLINE_FUNCTION ReferenceState generate_global_gw_fields(const GravityWaveTest& t, const r_def lat, const r_def z) {
  const r_def T_EQUATOR = 300.0;
  const r_def p_equator = t.surface_pressure;
  const r_def bigG = t.gravity * t.gravity / (t.bvf_square * t.cp);
  r_def u00 = t.u0;
  if (t.rotating) u00 = u00 + 2.0 * t.scaled_omega * t.scaled_radius;
  const r_def exp_fac = u00 * (lfric::dlibm::cos(2.0 * lat) - 1.0);
  const r_def tsurf =
      bigG + (T_EQUATOR - bigG) * lfric::dlibm::exp(-(t.u0 * t.bvf_square / (4.0 * (t.gravity * t.gravity))) * exp_fac);
  const r_def psurf =
      p_equator * lfric::dlibm::exp((t.u0 / (4.0 * bigG * t.rd)) * exp_fac) * lfric::dlibm::pow(tsurf / T_EQUATOR, t.cp / t.rd);
  const r_def pressure =
      psurf * lfric::dlibm::pow((bigG / tsurf) * lfric::dlibm::exp(-t.bvf_square * z / t.gravity) + 1.0 - (bigG / tsurf), t.cp / t.rd);
  const r_def temperature =
      bigG * (1.0 - lfric::dlibm::exp(t.bvf_square * z / t.gravity)) + tsurf * lfric::dlibm::exp(t.bvf_square * z / t.gravity);
  ReferenceState s;
  s.rho = pressure / (t.rd * temperature);
  s.exner = lfric::dlibm::pow(pressure / t.p_zero, t.kappa);
  s.theta = temperature / s.exner;
  return s;
}

// Port of generate_global_gw_pert: the potential-temperature perturbation.
KOKKOS_INLINE_FUNCTION r_def generate_global_gw_pert(const GravityWaveTest& t, const r_def lon, const r_def lat, const r_def z) {
  const r_def D = 625000.0, PHIC = 0.0, DELTA_THETA = 1.0, LZ = 10000.0;
  const r_def sin_tmp = lfric::dlibm::sin(lat) * lfric::dlibm::sin(PHIC);
  const r_def cos_tmp = lfric::dlibm::cos(lat) * lfric::dlibm::cos(PHIC);
  const r_def lambda_c = t.pert_centre / 180.0 * PI;
  const r_def r = t.scaled_radius * lfric::dlibm::acos(sin_tmp + cos_tmp * lfric::dlibm::cos(lon - lambda_c));
  const r_def D_scaled = t.pert_width_scaling * D / t.scaling_factor;
  const r_def shape_function = (D_scaled * D_scaled) / (D_scaled * D_scaled + r * r);
  return DELTA_THETA * shape_function * lfric::dlibm::sin(PI * z / LZ);
}

// Port of reference_profile on the sphere: the gravity-wave or the
// constant-lapse-rate test.
KOKKOS_INLINE_FUNCTION ReferenceState reference_profile(const GravityWaveTest& t, const r_def xyz[3]) {
  if (t.planar) {
    // The planar branch for the gravity-wave (and isot_atm) tests: constant
    // buoyancy frequency from theta_surf at z = 0.
    if (t.const_lapse_rate) {
      KOKKOS_IF_ON_HOST(throw std::runtime_error("planar const_lapse_rate is not ported");)
      KOKKOS_IF_ON_DEVICE(Kokkos::abort("planar const_lapse_rate is not ported");)
    }
    const r_def z = xyz[2];
    const r_def exner_surf = lfric::dlibm::pow(t.surface_pressure / t.p_zero, t.kappa);
    ReferenceState s;
    if (t.cold_bubble_x || t.warm_bubble || t.warm_bubble_3d) {  // neutral: theta_surf throughout
      s.theta = t.theta_surf;
      s.exner = exner_surf - t.gravity / (t.cp * t.theta_surf) * z;
    } else if (t.bryan_fritsch || t.grabowski_clark) {  // reference_profile's default branch: constant
      s.theta = t.theta_surf;
      s.exner = exner_surf;
    } else if (t.isot_cold) {
      s.theta = t.theta_surf * lfric::dlibm::exp(t.gravity / (t.theta_surf * t.cp) * z);
      s.exner = exner_surf * lfric::dlibm::exp(-t.gravity / (t.theta_surf * t.cp) * z);
    } else {
      const r_def nsq_over_g = t.bvf_square / t.gravity;
      s.theta = t.theta_surf * lfric::dlibm::exp(nsq_over_g * z);
      s.exner = exner_surf - t.gravity * t.gravity / (t.cp * t.theta_surf * t.bvf_square) * (1.0 - lfric::dlibm::exp(-nsq_over_g * z));
    }
    s.rho = t.p_zero / (t.rd * s.theta) * lfric::dlibm::pow(s.exner, (1.0 - t.kappa) / t.kappa);
    return s;
  }
  r_def lon, lat, r;
  xyz2llr(xyz[0], xyz[1], xyz[2], lon, lat, r);
  const r_def z = r - t.scaled_radius;
  if (t.isothermal) {
    const r_def temperature = t.theta_surf;
    const r_def p = t.p_zero * lfric::dlibm::exp(-t.gravity * z / (t.rd * temperature));
    ReferenceState s;
    s.exner = lfric::dlibm::pow(p / t.p_zero, t.kappa);
    s.theta = temperature / s.exner;
    s.rho = p / (t.rd * temperature);
    return s;
  }
  if (t.const_lapse_rate) {
    const r_def lapse_rate = 0.0065;
    const r_def temperature = t.theta_surf - lapse_rate * z;
    const r_def p = t.p_zero * lfric::dlibm::pow(1.0 - lapse_rate / t.theta_surf * z, t.gravity / (t.rd * lapse_rate));
    ReferenceState s;
    s.exner = lfric::dlibm::pow(p / t.p_zero, t.kappa);
    s.theta = temperature / s.exner;
    s.rho = p / (t.rd * temperature);
    return s;
  }
  return generate_global_gw_fields(t, lat, z);
}

// Port of analytic_temperature for the gravity-wave test on the sphere:
// potential temperature at a point.
KOKKOS_INLINE_FUNCTION r_def analytic_temperature(const GravityWaveTest& t, const r_def xyz[3]) {
  if (t.sbr_alt) {
    r_def lon, lat, radius;
    xyz2llr(xyz[0], xyz[1], xyz[2], lon, lat, radius);
    return sbr_alt_temperature(t, lon, lat, radius);
  }
  if (t.deep_baroclinic) {
    r_def lon, lat, radius;
    xyz2llr(xyz[0], xyz[1], xyz[2], lon, lat, radius);
    return deep_baroclinic_wave(t, lon, lat, radius - t.scaled_radius).theta;
  }
  if (t.const_lapse_rate || t.isothermal || t.isot_cold) return reference_profile(t, xyz).theta;  // no perturbation
  if (t.cold_bubble_x) {
    // The cold bubble: theta lowered by 7.5 (cos(pi l) + 1) / exner within an
    // ellipse of radii XR = 4 km, ZR = 2 km centred at (0, 3 km).
    const ReferenceState ref = reference_profile(t, xyz);
    const r_def xc = 0.0, xr = 4000.0, zc_cold = 3000.0, zr = 2000.0;
    const r_def ax = (xyz[0] - xc) / xr, az = (xyz[2] - zc_cold) / zr;
    const r_def l = std::sqrt(ax * ax + az * az);
    r_def temperature = ref.theta;
    if (l <= 1.0) {
      const r_def dt = 15.0 / 2.0 * (lfric::dlibm::cos(PI * l) + 1.0);
      temperature = temperature - dt / ref.exner;
    }
    return temperature;
  }
  if (t.warm_bubble) {
    // Robert's bubble: theta raised by 0.5 within 50 m of (0, 260 m), with a
    // Gaussian fall-off of width 100 m beyond.
    const r_def xc = 0.0, zc_hot = 260.0;
    const r_def dx = xyz[0] - xc, dz = xyz[2] - zc_hot;
    const r_def l = std::sqrt(dx * dx + dz * dz);
    r_def dt;
    if (l <= 50.0) {
      dt = 0.5;
    } else {
      dt = 0.5 * lfric::dlibm::exp(-((l - 50.0) * (l - 50.0)) / (100.0 * 100.0));
    }
    return reference_profile(t, xyz).theta + dt;
  }
  if (t.warm_bubble_3d) {
    // Kelly and Giraldo's bubble: theta raised by 0.25 (1 + cos(pi l / 250))
    // within 250 m of (0, 0, 350 m).
    const r_def xc = 0.0, yc = 0.0, zc_3d = 350.0;
    const r_def dx = xyz[0] - xc, dy = xyz[1] - yc, dz = xyz[2] - zc_3d;
    const r_def l = std::sqrt(dx * dx + dy * dy + dz * dz);
    r_def dt;
    if (std::abs(l) <= 250.0) {
      dt = 0.25 * (1.0 + lfric::dlibm::cos(PI * l / 250.0));
    } else {
      dt = 0.0;
    }
    return reference_profile(t, xyz).theta + dt;
  }
  if (t.grabowski_clark) {
    // Constant stability 1.3e-5 per metre from a surface temperature of 283 K.
    const r_def t0 = 283.0 * fortran_real_pow(t.p_zero / t.surface_pressure, t.kappa);
    const r_def s = 1.3e-5;
    return t0 * lfric::dlibm::exp(s * xyz[2]);
  }
  if (t.bryan_fritsch) {
    // The bubble as a factor on theta (init_saturated_profile_alg multiplies by
    // it): 1 + 2 cos^2(pi l / 2) / 300 within an ellipse of radii 2 km about
    // (0, 2 km).
    const r_def l = std::sqrt(fortran_real_pow((xyz[0] - 0.0) / 2000.0, 2.0) +
                              fortran_real_pow((xyz[2] - 2000.0) / 2000.0, 2.0));
    if (l <= 1.0) {
      const r_def dt = 2.0 * fortran_real_pow(lfric::dlibm::cos(PI * l / 2.0), 2.0);
      return 1.0 + dt / 300.0;
    }
    return 1.0;
  }
  if (t.planar) {
    // Skamarock and Klemp's perturbation (THETA0, XC, A, H of the Fortran).
    const r_def theta0 = 0.01, xc = 0.0, a = 5000.0, h = 10000.0;
    const r_def dx = xyz[0] - xc;
    return reference_profile(t, xyz).theta + theta0 * lfric::dlibm::sin(PI * xyz[2] / h) / (1.0 + dx * dx / (a * a));
  }
  r_def lon, lat, radius;
  xyz2llr(xyz[0], xyz[1], xyz[2], lon, lat, radius);
  const r_def temperature = reference_profile(t, xyz).theta;
  return temperature + generate_global_gw_pert(t, lon, lat, radius - t.scaled_radius);
}

// Port of analytic_pressure for the gravity-wave test: Exner pressure.
KOKKOS_INLINE_FUNCTION r_def analytic_pressure(const GravityWaveTest& t, const r_def xyz[3]) {
  if (t.sbr_alt) return 280.0 / analytic_temperature(t, xyz);  // isothermal: exner = t0 / theta
  if (t.deep_baroclinic) {
    r_def lon, lat, radius;
    xyz2llr(xyz[0], xyz[1], xyz[2], lon, lat, radius);
    return deep_baroclinic_wave(t, lon, lat, radius - t.scaled_radius).exner;
  }
  return reference_profile(t, xyz).exner;
}

// Port of analytic_moisture for the deep baroclinic wave: the vapour mixing ratio.
KOKKOS_INLINE_FUNCTION r_def analytic_moisture(const GravityWaveTest& t, const r_def xyz[3]) {
  r_def lon, lat, radius;
  xyz2llr(xyz[0], xyz[1], xyz[2], lon, lat, radius);
  return deep_baroclinic_wave(t, lon, lat, radius - t.scaled_radius).mr_v;
}

// analytic_moisture for the Grabowski-Clark test: the vapour mixing ratio for
// a relative humidity of 1 within 200 m of (0, 800 m), 0.2 beyond 300 m and a
// cos^2 ramp between; mr_sat is the saturation mixing ratio.
KOKKOS_INLINE_FUNCTION r_def grabowski_clark_moisture(const r_def xyz[3], const r_def mr_sat, const r_def recip_epsilon) {
  const r_def xc = 0.0, zc = 800.0, r1 = 300.0, r2 = 200.0, h0 = 0.2;
  const r_def r = std::sqrt(fortran_real_pow(xyz[0] - xc, 2.0) + fortran_real_pow(xyz[2] - zc, 2.0));
  r_def rel_hum;
  if (r <= r2) {
    rel_hum = 1.0;
  } else if (r <= r1) {
    rel_hum = h0 + (1.0 - h0) * fortran_real_pow(lfric::dlibm::cos(PI * (r - r2) / (2.0 * (r1 - r2))), 2.0);
  } else {
    rel_hum = h0;
  }
  return rel_hum * mr_sat / (1.0 + (1.0 - rel_hum) * mr_sat * recip_epsilon);
}

}  // namespace lfric::idealised
