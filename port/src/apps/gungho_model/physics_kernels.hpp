// Kernels of gungho_model's generic physics path (physics.cpp): the theta
// and wind forcings, the cell-centre winds and the cloud scheme, each a
// functor carrying the Fortran kernel's metadata, with an operator() for one
// column (or one dof), run by psy::invoke. Ports of the kernels named in each
// comment; see physics.cpp for the algorithms that call them.
//
// Where a Fortran kernel reads a module-level setting (scaling_factor, kappa,
// omega, p_zero, scaled_radius) the functor holds it as a member.
#pragma once

#include <Kokkos_Core.hpp>

#include "apps/gungho_model/physics.hpp"
#include "infrastructure/constants.hpp"
#include "infrastructure/kernel.hpp"
#include "science/coordinates.hpp"
#include "science/idealised.hpp"

namespace gungho_model::phys {

using lfric::PI;
using lfric::r_def;
namespace psy = lfric::psy;
using psy::ANY_DISCONTINUOUS_SPACE;
using psy::ANY_SPACE;
using psy::CELL_COLUMN;
using psy::DOF;
using psy::GH_EVALUATOR;
using psy::GH_INC;
using psy::GH_INTEGER;
using psy::GH_READ;
using psy::GH_REAL;
using psy::GH_READWRITE;
using psy::GH_WRITE;
using psy::W2;
using psy::W3;
using psy::Wtheta;
using psy::field;
using psy::field_vector;
using psy::scalar;

// held_suarez_forcings_mod
inline constexpr r_def hs_sigma_b = 0.7, hs_kf = 1.0 / 86400.0, hs_ka = hs_kf / 40.0, hs_ks = hs_kf / 4.0;
inline constexpr r_def hs_t_min = 200.0, hs_t_surf = 315.0, hs_dt_eq_pole = 60.0, hs_static_stability = 10.0;

// x**n for an integer n as gfortran -Og evaluates it: libgcc's __powidf2
// (repeated squaring; checked against gfortran for n = 2 to 10).
KOKKOS_INLINE_FUNCTION r_def fortran_powi(r_def x, int n) {
  unsigned m = static_cast<unsigned>(n < 0 ? -n : n);
  r_def y = (m % 2) ? x : 1.0;
  while (m >>= 1) {
    x = x * x;
    if (m % 2) y = y * x;
  }
  return n < 0 ? 1.0 / y : y;
}

// deep_hot_jupiter_forcings_mod: day- and night-side temperatures, a
// polynomial in log10(height / h_high) adjusted at high and low pressure.
KOKKOS_INLINE_FUNCTION r_def dhj_side_temp(const bool day, const r_def exner, const r_def height, const r_def p_zero,
                                           const r_def kappa) {
  const r_def p_low = 100.0, p_high = 1.0e6;
  const r_def t_low = day ? 1000.0 : 250.0, alpha = day ? 0.015 : 0.10, beta = day ? -120.0 : 100.0;
  const r_def h_low = 2833333.3333333246, h_high = 10166666.666666657;
  const r_def pressure = p_zero * lfric::idealised::fortran_real_pow(exner, 1.0 / kappa);
  r_def lh;
  if (height <= h_low)
    lh = Kokkos::log10(h_low / h_high);
  else if (height >= h_high)
    lh = Kokkos::log10(h_high / h_high);
  else
    lh = Kokkos::log10(height / h_high);
  r_def t_active;
  if (day) {
    t_active = 1.47255194e+03 - 2.10792942e+03 * lh - 2.14940583e+04 * fortran_powi(lh, 2) -
               5.70631448e+05 * fortran_powi(lh, 3) - 4.27527770e+06 * fortran_powi(lh, 4) -
               1.37981342e+07 * fortran_powi(lh, 5) - 1.55828322e+07 * fortran_powi(lh, 6) +
               2.55667194e+07 * fortran_powi(lh, 7) + 1.02354499e+08 * fortran_powi(lh, 8) +
               1.22122184e+08 * fortran_powi(lh, 9) + 5.28052053e+07 * fortran_powi(lh, 10);
  } else {
    t_active = 4.75007738e+02 - 2.33169450e+03 * lh - 2.15104001e+04 * fortran_powi(lh, 2) -
               3.12941407e+05 * fortran_powi(lh, 3) - 2.19075899e+04 * fortran_powi(lh, 4) +
               1.54282163e+07 * fortran_powi(lh, 5) + 9.65080096e+07 * fortran_powi(lh, 6) +
               2.85808438e+08 * fortran_powi(lh, 7) + 4.67082601e+08 * fortran_powi(lh, 8) +
               4.06668435e+08 * fortran_powi(lh, 9) + 1.47801814e+08 * fortran_powi(lh, 10);
  }
  if (pressure >= p_high) return t_active + beta * (1.0 - Kokkos::exp(Kokkos::log10(p_high / pressure)));
  if (pressure < p_low) {
    const r_def t = t_active * Kokkos::exp(alpha * Kokkos::log10(pressure / p_low));
    return t > t_low ? t : t_low;
  }
  return t_active;
}

KOKKOS_INLINE_FUNCTION r_def dhj_newton_frequency(const r_def height) {
  const r_def h_low = 2833333.3333333246, h_high = 10166666.666666657;
  if (height <= h_low) return 0.0;
  const r_def lh = height >= h_high ? Kokkos::log10(h_high / h_high) : Kokkos::log10(height / h_high);
  return 1.0 / lfric::idealised::fortran_real_pow(10.0, 3.64396238 - 6.62330063 * lh - 15.19454913 * fortran_powi(lh, 2) -
                                                            58.13043383 * fortran_powi(lh, 3) -
                                                            50.34836486 * fortran_powi(lh, 4));
}

// enforce_lower_bound_kernel: field = max(field, bound), as the Fortran
// writes it (a clip, so a NaN stays).
struct enforce_lower_bound_kernel {
  static constexpr const char* name = "enforce_lower_bound";
  static constexpr auto meta_args =
      psy::args(field(GH_REAL, GH_READWRITE, ANY_DISCONTINUOUS_SPACE(1)), scalar(GH_REAL, GH_READ));
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& f, const r_def& lower_bound) const {
    for (int k = 0; k < col.nlayers; ++k)
      for (int df = 0; df < f.ndf(); ++df)
        if (f(df, k) < lower_bound) f(df, k) = lower_bound;
  }
};

// sample_w3_to_wtheta_kernel (64-bit): linear interpolation in height, and
// in log space at the top when both values are positive.
struct sample_w3_to_wtheta_kernel {
  static constexpr const char* name = "sample_w3_to_wtheta";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, Wtheta),   // field_wt
                                              field(GH_REAL, GH_READ, W3),        // field_w3
                                              field(GH_REAL, GH_READ, Wtheta),    // height_wt
                                              field(GH_REAL, GH_READ, W3));       // height_w3
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& field_wt, const psy::in<>& field_w3,
                               const psy::in<>& height_wt, const psy::in<>& height_w3) const {
    r_def denom = height_w3(0, 1) - height_w3(0, 0);
    r_def upper = height_wt(0, 0) - height_w3(0, 0);
    r_def lower = height_w3(0, 1) - height_wt(0, 0);
    field_wt(0, 0) = upper / denom * field_w3(0, 1) + lower / denom * field_w3(0, 0);
    for (int k = 1; k < col.nlayers; ++k) {
      denom = height_w3(0, k) - height_w3(0, k - 1);
      upper = height_wt(0, k) - height_w3(0, k - 1);
      lower = height_w3(0, k) - height_wt(0, k);
      field_wt(0, k) = upper / denom * field_w3(0, k) + lower / denom * field_w3(0, k - 1);
    }
    const int k = col.nlayers;
    denom = height_w3(0, k - 1) - height_w3(0, k - 2);
    upper = height_wt(0, k) - height_w3(0, k - 2);
    lower = height_w3(0, k - 1) - height_wt(0, k);
    r_def top;
    if (field_w3(0, k - 1) > 0.0 && field_w3(0, k - 2) > 0.0) {
      const r_def log_top = upper / denom * Kokkos::log(field_w3(0, k - 1)) +
                            lower / denom * Kokkos::log(field_w3(0, k - 2));
      top = Kokkos::exp(log_top);
    } else {
      top = upper / denom * field_w3(0, k - 1) + lower / denom * field_w3(0, k - 2);
    }
    field_wt(0, k) = top;
  }
};

// nodal_xyz_coordinates_kernel: the Cartesian position of each node of the
// updated space, from the coordinate field's basis functions at that node
// (native coordinates only). `transform` stands in for the kernel's geometry,
// topology, coord_system and scaled_radius scalars.
struct nodal_xyz_coordinates_kernel {
  static constexpr const char* name = "nodal_xyz_coordinates";
  static constexpr auto meta_args = psy::args(field_vector<3>(GH_REAL, GH_WRITE, ANY_SPACE(1)),             // nodal_x, y, z
                                              field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(9)),              // chi
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3)));         // panel_id
  static constexpr auto meta_funcs = psy::funcs(psy::func(ANY_SPACE(9), psy::GH_BASIS));
  static constexpr auto gh_shape = GH_EVALUATOR;
  static constexpr auto operates_on = CELL_COLUMN;
  lfric::coords::ChiTransform transform;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::ColumnFieldVector<r_def, 3>& nodal,
                               const psy::in_vector<3>& chi, const psy::in<>& panel_id,
                               const psy::Basis& basis_chi) const {
    const int ipanel = static_cast<int>(panel_id(0, 0));
    for (int k = 0; k < col.nlayers; ++k)
      for (int df_x = 0; df_x < nodal.ndf(); ++df_x) {
        r_def coords[3] = {0.0, 0.0, 0.0};
        for (int df_chi = 0; df_chi < chi.ndf(); ++df_chi) {
          coords[0] = coords[0] + chi(0, df_chi, k) * basis_chi(0, df_chi, df_x);
          coords[1] = coords[1] + chi(1, df_chi, k) * basis_chi(0, df_chi, df_x);
          coords[2] = coords[2] + chi(2, df_chi, k) * basis_chi(0, df_chi, df_x);
        }
        lfric::coords::alphabetar2xyz(coords[0], coords[1], coords[2] + transform.scaled_radius, ipanel,
                                      nodal(0, df_x, k), nodal(1, df_x, k), nodal(2, df_x, k));
      }
  }
};

// convert_cart2sphere_vector_kernel: a Cartesian vector at each dof (field_vec_1..3, updated in place) to
// zonal, meridional and radial components at the position coord_vec_1..3 (cart2sphere_scalar in coord_transform_mod).
struct convert_cart2sphere_vector_kernel {
  static constexpr const char* name = "convert_cart2sphere_vector";
  static constexpr auto meta_args = psy::args(field_vector<3>(GH_REAL, GH_READWRITE, ANY_SPACE(1)),
                                              field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(1)));
  static constexpr auto operates_on = DOF;

  LFRIC_KERNEL void operator()(r_def& su, r_def& sv, r_def& sw, const r_def vx, const r_def vy,
                               const r_def vz) const {
    const r_def t = vx * vx + vy * vy;
    const r_def r = psy::sqrt(t + vz * vz);
    const r_def s1 = (-vy * su + vx * sv) / t;
    const r_def s2 = (-vx * vz * su - vy * vz * sv + t * sw) / (r * r * psy::sqrt(t));
    sw = (vx * su + vy * sv + vz * sw) / r;
    const r_def phi = 0.5 * PI - psy::acos(vz / r);
    su = s1 * r * psy::cos(phi);
    sv = s2 * r;
  }
};

// set_any_dof_kernel: one dof of every cell (one-based, as in the Fortran) is set to a value.
struct set_any_dof_kernel {
  static constexpr const char* name = "set_any_dof";
  static constexpr auto meta_args =
      psy::args(field(GH_REAL, GH_INC, ANY_SPACE(1)), scalar(GH_INTEGER, GH_READ), scalar(GH_REAL, GH_READ));
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& f, const int& dof_to_update,
                               const r_def& value) const {
    for (int k = 0; k < col.nlayers; ++k) f(dof_to_update - 1, k) = value;
  }
};

// held_suarez_fv_wind_kernel: Rayleigh friction on the horizontal wind below
// sigma_b; the vertical faces are zeroed. `scaling` is planet_config_mod's
// scaling_factor, which held_suarez_damping applies.
struct held_suarez_fv_wind_kernel {
  static constexpr const char* name = "held_suarez_fv_wind";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_INC, W2),      // du
                                              field(GH_REAL, GH_READ, W2),     // u
                                              field(GH_REAL, GH_READ, W2),     // w2_rmultiplicity
                                              field(GH_REAL, GH_READ, W3),     // exner
                                              field(GH_REAL, GH_READ, Wtheta), // exner_in_wth
                                              scalar(GH_REAL, GH_READ),        // kappa
                                              scalar(GH_REAL, GH_READ));       // dt
  static constexpr auto operates_on = CELL_COLUMN;
  r_def scaling = 1.0;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& du, const psy::in<>& u,
                               const psy::in<>& w2_rmultiplicity, const psy::in<>& exner,
                               const psy::in<>& exner_in_wth, const r_def& kappa, const r_def& dt) const {
    const r_def exner0 = exner_in_wth(0, 0);
    for (int k = 0; k < col.nlayers; ++k) {
      const r_def sigma = lfric::idealised::fortran_real_pow(exner(0, k) / exner0, 1.0 / kappa);
      const r_def sf0 = (sigma - hs_sigma_b) / (1.0 - hs_sigma_b);
      const r_def sigma_func = sf0 > 0.0 ? sf0 : 0.0;
      r_def damping = -hs_kf * sigma_func;
      damping = damping * scaling;
      for (int df = 0; df < 4; ++df) du(df, k) = du(df, k) + damping * u(df, k) * dt * w2_rmultiplicity(df, k);
      du(4, k) = 0.0;
      du(5, k) = 0.0;
    }
  }
};

// The longitude and latitude of a column's centre: the mean of the
// coordinate field's values at the column's bottom (chi2llr, native,
// unrotated: alphabetar2llr).
struct ColumnCentre {
  r_def lon, lat;
};

KOKKOS_INLINE_FUNCTION ColumnCentre column_centre(const psy::in_vector<3>& chi, const psy::in<>& panel_id,
                                                  const lfric::coords::ChiTransform& transform) {
  const int ipanel = static_cast<int>(panel_id(0, 0));
  const int ndf_chi = chi.ndf();
  r_def coords[3] = {0.0, 0.0, 0.0};
  for (int df = 0; df < ndf_chi; ++df) {
    coords[0] = coords[0] + chi(0, df, 0) / ndf_chi;
    coords[1] = coords[1] + chi(1, df, 0) / ndf_chi;
    coords[2] = coords[2] + chi(2, df, 0) / ndf_chi;
  }
  r_def x, y, z, lon, lat, r;
  lfric::coords::alphabetar2xyz(coords[0], coords[1], coords[2] + transform.scaled_radius, ipanel, x, y, z);
  lfric::idealised::xyz2llr(x, y, z, lon, lat, r);
  return {lon, lat};
}

// held_suarez_newton_frequency (held_suarez_forcings_mod), the rate at height sigma and latitude cosine cl.
KOKKOS_INLINE_FUNCTION r_def held_suarez_frequency(const r_def sigma, const r_def cl, const r_def scaling) {
  const r_def sf0 = (sigma - hs_sigma_b) / (1.0 - hs_sigma_b);
  const r_def sigma_func = sf0 > 0.0 ? sf0 : 0.0;
  const r_def cl2 = cl * cl;
  r_def freq = hs_ka + (hs_ks - hs_ka) * sigma_func * (cl2 * cl2);
  return freq * scaling;
}

// held_suarez_fv_kernel: Newtonian relaxation of theta towards the
// Held-Suarez equilibrium profile at the column's latitude.
struct held_suarez_fv_kernel {
  static constexpr const char* name = "held_suarez_fv";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_READWRITE, Wtheta),                    // dtheta
                                              field(GH_REAL, GH_READ, Wtheta),                         // theta
                                              field(GH_REAL, GH_READ, Wtheta),                         // exner_in_wth
                                              field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(9)),         // chi
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),     // panel_id
                                              scalar(GH_REAL, GH_READ),                                // kappa
                                              scalar(GH_REAL, GH_READ));                               // dt
  static constexpr auto operates_on = CELL_COLUMN;
  lfric::coords::ChiTransform transform;
  r_def scaling = 1.0;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& dtheta, const psy::in<>& theta,
                               const psy::in<>& exner_in_wth, const psy::in_vector<3>& chi,
                               const psy::in<>& panel_id, const r_def& kappa, const r_def& dt) const {
    const ColumnCentre c = column_centre(chi, panel_id, transform);
    const r_def exner0 = exner_in_wth(0, 0);
    const r_def cl = Kokkos::cos(c.lat), sl = Kokkos::sin(c.lat);
    for (int k = 0; k <= col.nlayers; ++k) {
      const r_def exner = exner_in_wth(0, k);
      const r_def sigma = lfric::idealised::fortran_real_pow(exner / exner0, 1.0 / kappa);
      const r_def a = hs_t_min / exner;
      const r_def e = hs_t_surf - hs_dt_eq_pole * sl * sl - hs_static_stability * Kokkos::log(exner) * cl * cl / kappa;
      const r_def theta_eq = a > e ? a : e;
      const r_def freq = held_suarez_frequency(sigma, cl, scaling);
      dtheta(0, k) = -freq * (theta(0, k) - theta_eq) * dt;
    }
  }
};

// tidally_locked_earth_kernel: the same relaxation towards a day-night equilibrium profile.
struct tidally_locked_earth_kernel {
  static constexpr const char* name = "tidally_locked_earth";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_READWRITE, Wtheta),                    // dtheta
                                              field(GH_REAL, GH_READ, Wtheta),                         // theta
                                              field(GH_REAL, GH_READ, Wtheta),                         // exner_in_wth
                                              field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(9)),         // chi
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),     // panel_id
                                              scalar(GH_REAL, GH_READ),                                // kappa
                                              scalar(GH_REAL, GH_READ));                               // dt
  static constexpr auto operates_on = CELL_COLUMN;
  lfric::coords::ChiTransform transform;
  r_def scaling = 1.0;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& dtheta, const psy::in<>& theta,
                               const psy::in<>& exner_in_wth, const psy::in_vector<3>& chi,
                               const psy::in<>& panel_id, const r_def& kappa, const r_def& dt) const {
    const ColumnCentre c = column_centre(chi, panel_id, transform);
    const r_def exner0 = exner_in_wth(0, 0);
    const r_def cl = Kokkos::cos(c.lat);
    for (int k = 0; k <= col.nlayers; ++k) {
      const r_def exner = exner_in_wth(0, k);
      const r_def sigma = lfric::idealised::fortran_real_pow(exner / exner0, 1.0 / kappa);
      const r_def theta1 = 200.0 / exner;
      const r_def theta2 = 315.0 + 60.0 * Kokkos::cos(c.lon) * cl - 10.0 * (Kokkos::log(exner) / kappa) * cl * cl;
      const r_def theta_eq = theta1 > theta2 ? theta1 : theta2;
      const r_def freq = held_suarez_frequency(sigma, cl, scaling);
      dtheta(0, k) = -freq * (theta(0, k) - theta_eq) * dt;
    }
  }
};

// The level nearest z_strat and the sigma there (earth_like and
// shallow_hot_jupiter). minloc gives a one-based index into the column, which
// the kernels add to the column's first dof, so exner_strat is taken one
// level above the level nearest z_strat (kept as in the Fortran).
KOKKOS_INLINE_FUNCTION r_def stratosphere_sigma(const psy::Column& col, const psy::in<>& exner_in_wth,
                                                const psy::in<>& height_wth, const r_def z_strat, const r_def kappa) {
  int strat_loc = 1;
  r_def best = psy::abs(height_wth(0, 0) - z_strat);
  for (int k = 1; k <= col.nlayers; ++k) {
    const r_def d = psy::abs(height_wth(0, k) - z_strat);
    if (d < best) {
      best = d;
      strat_loc = k + 1;
    }
  }
  const r_def exner_strat = exner_in_wth(0, strat_loc);
  return lfric::idealised::fortran_real_pow(exner_strat / exner_in_wth(0, 0), 1.0 / kappa);
}

// earth_like_kernel: relaxation towards the Earth-like equilibrium profile
// (stratosphere at 12 km).
struct earth_like_kernel {
  static constexpr const char* name = "earth_like";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_READWRITE, Wtheta),                    // dtheta
                                              field(GH_REAL, GH_READ, Wtheta),                         // theta
                                              field(GH_REAL, GH_READ, Wtheta),                         // exner_in_wth
                                              field(GH_REAL, GH_READ, Wtheta),                         // height_wth
                                              field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(9)),         // chi
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),     // panel_id
                                              scalar(GH_REAL, GH_READ),                                // kappa
                                              scalar(GH_REAL, GH_READ));                               // dt
  static constexpr auto operates_on = CELL_COLUMN;
  lfric::coords::ChiTransform transform;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& dtheta, const psy::in<>& theta,
                               const psy::in<>& exner_in_wth, const psy::in<>& height_wth,
                               const psy::in_vector<3>& chi, const psy::in<>& panel_id, const r_def& kappa,
                               const r_def& dt) const {
    const ColumnCentre c = column_centre(chi, panel_id, transform);
    const r_def exner0 = exner_in_wth(0, 0);
    const r_def sl = Kokkos::sin(c.lat);
    const r_def z_strat = 1.2e4;
    const r_def sigma_strat = stratosphere_sigma(col, exner_in_wth, height_wth, z_strat, kappa);
    for (int k = 0; k <= col.nlayers; ++k) {
      const r_def exner = exner_in_wth(0, k);
      const r_def sigma = lfric::idealised::fortran_real_pow(exner / exner0, 1.0 / kappa);
      const r_def t_surf = 288.0, gamma_trop = 6.5e-3, stab = 2.0, dt_eq_pole = 60.0;
      const r_def layer_height = height_wth(0, k);
      r_def beta_trop, t_vert;
      if (layer_height <= z_strat) {
        beta_trop = Kokkos::sin((PI * (sigma - sigma_strat)) / (2.0 * (1.0 - sigma_strat)));
        t_vert = t_surf - gamma_trop * (z_strat + (layer_height - z_strat) * 0.5) +
                 lfric::idealised::fortran_real_pow(
                     lfric::idealised::fortran_real_pow(gamma_trop * (layer_height - z_strat) * 0.5, 2.0) + stab * stab,
                     0.5);
      } else {
        beta_trop = 0.0;
        t_vert = t_surf - gamma_trop * z_strat + stab;
      }
      const r_def theta_eq = (t_vert + beta_trop * dt_eq_pole * ((1.0 / 3.0) - sl * sl)) / exner;
      const r_def freq = 1.0 / 1.296e6;  // 1 / TAU_NEWTON
      dtheta(0, k) = -freq * (theta(0, k) - theta_eq) * dt;
    }
  }
};

// shallow_hot_jupiter_kernel: relaxation towards the shallow hot Jupiter's
// day-night profile (stratosphere at 2000 km). `omega` is planet_config_mod's.
struct shallow_hot_jupiter_kernel {
  static constexpr const char* name = "shallow_hot_jupiter";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_READWRITE, Wtheta),                    // dtheta
                                              field(GH_REAL, GH_READ, Wtheta),                         // theta
                                              field(GH_REAL, GH_READ, Wtheta),                         // exner_in_wth
                                              field(GH_REAL, GH_READ, Wtheta),                         // height_wth
                                              field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(9)),         // chi
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),     // panel_id
                                              scalar(GH_REAL, GH_READ),                                // kappa
                                              scalar(GH_REAL, GH_READ));                               // dt
  static constexpr auto operates_on = CELL_COLUMN;
  lfric::coords::ChiTransform transform;
  r_def omega = 0.0;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& dtheta, const psy::in<>& theta,
                               const psy::in<>& exner_in_wth, const psy::in<>& height_wth,
                               const psy::in_vector<3>& chi, const psy::in<>& panel_id, const r_def& kappa,
                               const r_def& dt) const {
    const ColumnCentre c = column_centre(chi, panel_id, transform);
    const r_def exner0 = exner_in_wth(0, 0);
    const r_def cl = Kokkos::cos(c.lat);
    const r_def z_strat = 2.0e6;
    const r_def sigma_strat = stratosphere_sigma(col, exner_in_wth, height_wth, z_strat, kappa);
    for (int k = 0; k <= col.nlayers; ++k) {
      const r_def exner = exner_in_wth(0, k);
      const r_def sigma = lfric::idealised::fortran_real_pow(exner / exner0, 1.0 / kappa);
      const r_def t_surf = 1600.0, gamma_trop = 2.0e-4, stab = 10.0, dt_eq_pole = 300.0;
      const r_def layer_height = height_wth(0, k);
      r_def beta_trop, t_vert;
      if (layer_height <= z_strat) {
        beta_trop = Kokkos::sin((PI * (sigma - sigma_strat)) / (2.0 * (1.0 - sigma_strat)));
        t_vert = t_surf - gamma_trop * (z_strat + (layer_height - z_strat) * 0.5) +
                 lfric::idealised::fortran_real_pow(
                     lfric::idealised::fortran_real_pow(gamma_trop * (layer_height - z_strat) * 0.5, 2.0) + stab * stab,
                     0.5);
      } else {
        beta_trop = 0.0;
        t_vert = t_surf - gamma_trop * z_strat + stab;
      }
      const r_def theta_eq = (t_vert + beta_trop * dt_eq_pole * Kokkos::cos(c.lon) * cl) / exner;
      const r_def freq = omega / PI;
      dtheta(0, k) = -freq * (theta(0, k) - theta_eq) * dt;
    }
  }
};

// deep_hot_jupiter_kernel: relaxation towards the day- and night-side
// temperatures of a deep hot Jupiter. `kappa` and `p_zero` are
// planet_config_mod's.
struct deep_hot_jupiter_kernel {
  static constexpr const char* name = "deep_hot_jupiter";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_READWRITE, Wtheta),                    // dtheta
                                              field(GH_REAL, GH_READ, Wtheta),                         // theta
                                              field(GH_REAL, GH_READ, Wtheta),                         // exner_in_wth
                                              field(GH_REAL, GH_READ, Wtheta),                         // height_wth
                                              field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(9)),         // chi
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),     // panel_id
                                              scalar(GH_REAL, GH_READ));                               // dt
  static constexpr auto operates_on = CELL_COLUMN;
  lfric::coords::ChiTransform transform;
  r_def kappa = 0.0, p_zero = 0.0;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& dtheta, const psy::in<>& theta,
                               const psy::in<>& exner_in_wth, const psy::in<>& height_wth,
                               const psy::in_vector<3>& chi, const psy::in<>& panel_id, const r_def& dt) const {
    const ColumnCentre c = column_centre(chi, panel_id, transform);
    const r_def cl = Kokkos::cos(c.lat);
    for (int k = 0; k <= col.nlayers; ++k) {
      const r_def exner = exner_in_wth(0, k);
      const r_def height = height_wth(0, k);
      const r_def t_night = dhj_side_temp(false, exner, height, p_zero, kappa);
      const r_def t_day = dhj_side_temp(true, exner, height, p_zero, kappa);
      r_def t_eq;
      if (c.lon >= -1.0 * PI / 2.0 && c.lon <= PI / 2.0)
        t_eq = lfric::idealised::fortran_real_pow(
            fortran_powi(t_night, 4) + (fortran_powi(t_day, 2) + fortran_powi(t_night, 2)) * (t_day + t_night) *
                                           (t_day - t_night) * Kokkos::cos(c.lon) * cl,
            0.25);
      else
        t_eq = t_night;
      const r_def theta_eq = t_eq / exner;
      const r_def dtheta_dt = dhj_newton_frequency(height) * (theta_eq - theta(0, k));
      dtheta(0, k) = dtheta_dt * dt;
    }
  }
};

// evap_condense_kernel: one dof's evaporation or condensation back to
// saturation, with the heat it releases.
struct evap_condense_kernel {
  static constexpr const char* name = "evap_condense";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, Wtheta),   // theta_inc
                                              field(GH_REAL, GH_READ, Wtheta),    // theta_n
                                              field(GH_REAL, GH_WRITE, Wtheta),   // mr_v_inc
                                              field(GH_REAL, GH_WRITE, Wtheta),   // mr_cl_inc
                                              field(GH_REAL, GH_READ, Wtheta),    // mr_v_n
                                              field(GH_REAL, GH_READ, Wtheta),    // mr_cl_n
                                              field(GH_REAL, GH_READ, Wtheta),    // exner_at_wt
                                              scalar(GH_REAL, GH_READ),           // Rd
                                              scalar(GH_REAL, GH_READ),           // Rv
                                              scalar(GH_REAL, GH_READ),           // cpd
                                              scalar(GH_REAL, GH_READ),           // cpv
                                              scalar(GH_REAL, GH_READ),           // cl
                                              scalar(GH_REAL, GH_READ));          // p_zero
  static constexpr auto operates_on = DOF;
  LFRIC_KERNEL void operator()(r_def& theta_inc, const r_def& theta_n, r_def& mr_v_inc, r_def& mr_cl_inc,
                               const r_def& mr_v_n, const r_def& mr_cl_n, const r_def& exner_at_wt, const r_def& Rd,
                               const r_def& Rv, const r_def& cpd, const r_def& cpv, const r_def& cl,
                               const r_def& p_zero) const {
    const r_def ref_temperature = 273.15;
    const r_def Lv0 = 2.501e6;  // latent_heat_h2o_condensation
    const r_def kappa = cpd / Rd;
    const r_def pressure = p_zero * lfric::idealised::fortran_real_pow(exner_at_wt, 1.0 / kappa);
    const r_def temperature = theta_n * exner_at_wt;
    const r_def cvd = cpd - Rd;
    const r_def cvv = cpv - Rv;
    const r_def cpm = cpd + mr_v_n * cpv + mr_cl_n * cl;
    const r_def cvm = cvd + mr_v_n * cvv + mr_cl_n * cl;
    const r_def Rm = Rd + mr_v_n * Rv;
    const r_def Lv = Lv0 - (cl - cpv) * (temperature - ref_temperature);
    const r_def mr_sat = qsaturation(temperature, 0.01 * pressure);
    r_def dm_v = (mr_v_n - mr_sat) / (1.0 + (mr_sat * lfric::idealised::fortran_real_pow(Lv, 2.0)) /
                                                (cpd * Rv * lfric::idealised::fortran_real_pow(temperature, 2.0)));
    if (dm_v < 0.0) dm_v = Kokkos::fmax(dm_v, -mr_cl_n);
    const r_def mr_cl_np1 = mr_cl_n + dm_v;
    const r_def theta_np1 =
        theta_n * (1.0 + dm_v * ((cvd * Lv / (cvm * cpd * temperature)) -
                                 (Rv / cvm) * (1.0 - ((Rd * cpm) / (cpd * Rm)))));
    theta_inc = theta_np1 - theta_n;
    mr_v_inc = -dm_v;
    mr_cl_inc = mr_cl_np1 - mr_cl_n;
  }
};

}  // namespace gungho_model::phys
