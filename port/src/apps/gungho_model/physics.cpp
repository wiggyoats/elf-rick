// Ports of LFRic's generic physics path in gungho_model (see physics.hpp).
#include "apps/gungho_model/physics.hpp"
#include "apps/gungho_model/atm_physics.hpp"
#include "apps/gungho_model/column_physics.hpp"
#include "apps/gungho_model/smagorinsky.hpp"

#include <Kokkos_Core.hpp>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

#include "apps/gungho_model/ffsl.hpp"
#include "apps/gungho_model/semi_implicit.hpp"
#include "infrastructure/constants.hpp"
#include "infrastructure/fortran_format.hpp"
#include "infrastructure/log.hpp"
#include "science/builtins.hpp"
#include "science/coordinates.hpp"
#include "science/idealised.hpp"
#include "science/mass_matrix_solver.hpp"
#include "science/operators.hpp"

namespace gungho_model {

using namespace lfric;

namespace {


PhysicsFields& fields(Model& model) {
  if (!model.physics) throw std::runtime_error("gungho_model port: physics fields are not initialised");
  return *model.physics;
}

// enforce_lower_bound_kernel (cells to the last edge cell): field = max(field, bound).
void enforce_lower_bound(const Field& f, const r_def lower_bound) {
  const auto d = f.data();
  const kernels::Dofmap map = f.fs().dofmap();
  const int nlayers = f.fs().nlayers(), ndf = f.fs().ndf();
  psy::for_each_cell(
      "enforce_lower_bound", f.fs().mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        for (int k = 0; k < nlayers; ++k)
          for (int df = 0; df < ndf; ++df) {
            const int i = map(cell, df) + k;
            if (d(i) < lower_bound) d(i) = lower_bound;
          }
      });
  f.set_dirty();
}

}  // namespace

// sample_w3_to_wtheta_code (64-bit): linear interpolation in height, and
// in log space at the top when both values are positive.
void sample_w3_to_wtheta(Model& model, const Field& field_wt, const Field& field_w3) {
  const auto wt = field_wt.data();
  const kernels::ConstData w3 = field_w3.data(), hwt = model.height_wth.data(), hw3 = model.height_w3.data();
  const kernels::Dofmap map_wt = field_wt.fs().dofmap(), map_w3 = field_w3.fs().dofmap();
  const int nlayers = field_wt.fs().nlayers();
  psy::for_each_cell(
      "sample_w3_to_wtheta", field_wt.fs().mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        const int t = map_wt(cell, 0), m = map_w3(cell, 0);
        r_def denom = hw3(m + 1) - hw3(m);
        r_def upper = hwt(t) - hw3(m);
        r_def lower = hw3(m + 1) - hwt(t);
        wt(t) = upper / denom * w3(m + 1) + lower / denom * w3(m);
        for (int k = 1; k < nlayers; ++k) {
          denom = hw3(m + k) - hw3(m + k - 1);
          upper = hwt(t + k) - hw3(m + k - 1);
          lower = hw3(m + k) - hwt(t + k);
          wt(t + k) = upper / denom * w3(m + k) + lower / denom * w3(m + k - 1);
        }
        const int k = nlayers;
        denom = hw3(m + k - 1) - hw3(m + k - 2);
        upper = hwt(t + k) - hw3(m + k - 2);
        lower = hw3(m + k - 1) - hwt(t + k);
        r_def top;
        if (w3(m + k - 1) > 0.0 && w3(m + k - 2) > 0.0) {
          const r_def log_top = upper / denom * Kokkos::log(w3(m + k - 1)) + lower / denom * Kokkos::log(w3(m + k - 2));
          top = Kokkos::exp(log_top);
        } else {
          top = upper / denom * w3(m + k - 1) + lower / denom * w3(m + k - 2);
        }
        wt(t + k) = top;
      });
  field_wt.set_dirty();
}

namespace {

// cart2sphere_scalar (coord_transform_mod), as in diagnostics.cpp.
KOKKOS_INLINE_FUNCTION void cart2sphere(const r_def vx, const r_def vy, const r_def vz, r_def& su, r_def& sv,
                                        r_def& sw) {
  const r_def t = vx * vx + vy * vy;
  const r_def r = Kokkos::sqrt(t + vz * vz);
  const r_def s1 = (-vy * su + vx * sv) / t;
  const r_def s2 = (-vx * vz * su - vy * vz * sv + t * sw) / (r * r * Kokkos::sqrt(t));
  sw = (vx * su + vy * sv + vz * sw) / r;
  const r_def phi = 0.5 * PI - Kokkos::acos(vz / r);
  su = s1 * r * Kokkos::cos(phi);
  sv = s2 * r;
}

// map_physics_winds with sample_physics_winds (native coordinates, lowest
// order, on the sphere): the zonal, meridional and radial wind at cell centres.
void map_physics_winds(Model& model, const Field& u1, const Field& u2, const Field& u3, const Field& wind) {
  const Coordinates& c = model.coordinates;
  const bool planar = !wind.fs().mesh().is_spherical();
  if ((c.transform.xyz && !planar) || c.transform.to_stretch)
    throw std::runtime_error("gungho_model port: map_physics_winds is ported for native coordinates only");
  const std::array<Field, 3> wind_map = {Field(u1.fs_ptr(), "wind_map"), Field(u1.fs_ptr(), "wind_map"),
                                         Field(u1.fs_ptr(), "wind_map")};
  for (const Field& f : wind_map) builtins::setval_c(f, 0.0);
  dg_convert_hdiv_native(model, wind_map, wind);
  if (planar) {  // the Cartesian components are the physics winds
    builtins::setval_X(u1, wind_map[0]);
    builtins::setval_X(u2, wind_map[1]);
    builtins::setval_X(u3, wind_map[2]);
    return;
  }

  // nodal_xyz_coordinates at the W3 node (cells to the last edge cell).
  const FunctionSpace& w3 = u1.fs();
  const FunctionSpace& wx = c.chi[0].fs();
  const std::array<Field, 3> xyz = {Field(u1.fs_ptr(), "physical_chi"), Field(u1.fs_ptr(), "physical_chi"),
                                    Field(u1.fs_ptr(), "physical_chi")};
  for (const Field& f : c.chi) ops::exchange_if_dirty(f);
  ops::exchange_if_dirty(c.panel_id);
  {
    std::vector<std::array<r_def, 3>> centre = {w3.nodal_coords(0)};
    const kernels::Basis basis = wx.basis_at(centre, false);
    const kernels::ConstData chi1 = c.chi[0].data(), chi2 = c.chi[1].data(), chi3 = c.chi[2].data(),
                             pid = c.panel_id.data();
    const kernels::Dofmap map_chi = wx.dofmap(), map_w3 = w3.dofmap(), map_pid = c.panel_id.fs().dofmap();
    const auto x = xyz[0].data(), y = xyz[1].data(), z = xyz[2].data();
    const int nlayers = w3.nlayers(), ndf_chi = wx.ndf();
    const r_def radius = c.transform.scaled_radius;
    psy::for_each_cell(
        "nodal_xyz_coordinates", w3.mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
          const int ipanel = static_cast<int>(pid(map_pid(cell, 0)));
          for (int k = 0; k < nlayers; ++k) {
            r_def p[3] = {0.0, 0.0, 0.0};
            for (int df = 0; df < ndf_chi; ++df) {
              const int i = map_chi(cell, df) + k;
              p[0] = p[0] + chi1(i) * basis(0, df, 0);
              p[1] = p[1] + chi2(i) * basis(0, df, 0);
              p[2] = p[2] + chi3(i) * basis(0, df, 0);
            }
            const int j = map_w3(cell, 0) + k;
            coords::alphabetar2xyz(p[0], p[1], p[2] + radius, ipanel, x(j), y(j), z(j));
          }
        });
  }
  // convert_cart2sphere_vector (dofs to the last annexed one).
  {
    const auto a = wind_map[0].data(), b = wind_map[1].data(), d = wind_map[2].data();
    const kernels::ConstData x = xyz[0].data(), y = xyz[1].data(), z = xyz[2].data();
    psy::for_each_dof(
        "convert_cart2sphere_vector", w3.last_dof_annexed(),
        KOKKOS_LAMBDA(const int df) { cart2sphere(x(df), y(df), z(df), a(df), b(df), d(df)); });
  }
  for (const Field& f : wind_map) f.set_dirty();
  builtins::setval_X(u1, wind_map[0]);
  builtins::setval_X(u2, wind_map[1]);
  builtins::setval_X(u3, wind_map[2]);
}


// Port of evap_condense_code (one dof).
KOKKOS_INLINE_FUNCTION void evap_condense_code(r_def& theta_inc, const r_def theta_n, r_def& mr_v_inc,
                                               r_def& mr_cl_inc, const r_def mr_v_n, const r_def mr_cl_n,
                                               const r_def exner_at_wt, const r_def Rd, const r_def Rv,
                                               const r_def cpd, const r_def cpv, const r_def cl,
                                               const r_def p_zero) {
  const r_def ref_temperature = 273.15;
  const r_def Lv0 = 2.501e6;  // latent_heat_h2o_condensation
  const r_def kappa = cpd / Rd;
  const r_def pressure = p_zero * idealised::fortran_real_pow(exner_at_wt, 1.0 / kappa);
  const r_def temperature = theta_n * exner_at_wt;
  const r_def cvd = cpd - Rd;
  const r_def cvv = cpv - Rv;
  const r_def cpm = cpd + mr_v_n * cpv + mr_cl_n * cl;
  const r_def cvm = cvd + mr_v_n * cvv + mr_cl_n * cl;
  const r_def Rm = Rd + mr_v_n * Rv;
  const r_def Lv = Lv0 - (cl - cpv) * (temperature - ref_temperature);
  const r_def mr_sat = qsaturation(temperature, 0.01 * pressure);
  r_def dm_v = (mr_v_n - mr_sat) / (1.0 + (mr_sat * idealised::fortran_real_pow(Lv, 2.0)) /
                                              (cpd * Rv * idealised::fortran_real_pow(temperature, 2.0)));
  if (dm_v < 0.0) dm_v = Kokkos::fmax(dm_v, -mr_cl_n);
  const r_def mr_cl_np1 = mr_cl_n + dm_v;
  const r_def theta_np1 =
      theta_n * (1.0 + dm_v * ((cvd * Lv / (cvm * cpd * temperature)) -
                               (Rv / cvm) * (1.0 - ((Rd * cpm) / (cpd * Rm)))));
  theta_inc = theta_np1 - theta_n;
  mr_v_inc = -dm_v;
  mr_cl_inc = mr_cl_np1 - mr_cl_n;
}

// get_rmultiplicity_fv for W2: one over the number of cells sharing each face.
Field compute_w2_rmultiplicity(Model& model) {
  const auto fs = model.fs(FsKind::W2);
  const Field mult(fs, "multiplicity"), ones(fs, "ones"), r(fs, "rmultiplicity");
  builtins::setval_c(mult, 0.0);
  builtins::setval_c(ones, 1.0);
  const auto md = mult.data();
  const kernels::Dofmap map = fs->dofmap();
  const int nlayers = fs->nlayers(), ndf = fs->ndf();
  const Mesh& mesh = fs->mesh();
  psy::for_each_cell_coloured(
      "multiplicity", mesh, mesh.last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        for (int df = 0; df < ndf; ++df)
          for (int k = 0; k < nlayers; ++k) md(map(cell, df) + k) = md(map(cell, df) + k) + 1.0;
      });
  mult.set_dirty();
  builtins::X_divideby_Y(r, ones, mult);
  return r;
}

// held_suarez_forcings_mod
constexpr r_def hs_sigma_b = 0.7, hs_kf = 1.0 / 86400.0, hs_ka = hs_kf / 40.0, hs_ks = hs_kf / 4.0;
constexpr r_def hs_t_min = 200.0, hs_t_surf = 315.0, hs_dt_eq_pole = 60.0, hs_static_stability = 10.0;

enum class ThetaForcing { HeldSuarez, EarthLike, TidallyLockedEarth, ShallowHotJupiter, DeepHotJupiter };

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
  const r_def pressure = p_zero * idealised::fortran_real_pow(exner, 1.0 / kappa);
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
  return 1.0 / idealised::fortran_real_pow(10.0, 3.64396238 - 6.62330063 * lh - 15.19454913 * fortran_powi(lh, 2) -
                                                     58.13043383 * fortran_powi(lh, 3) -
                                                     50.34836486 * fortran_powi(lh, 4));
}

// Ports of held_suarez_fv_code, earth_like_code, tidally_locked_earth_code and
// shallow_hot_jupiter_code (cells to the last edge cell): Newtonian relaxation
// of theta towards an equilibrium profile, evaluated at the longitude and
// latitude of the column's centre.
void theta_forcing(Model& model, const Field& dtheta, const r_def dt, const ThetaForcing kind) {
  const Settings& s = model.settings;
  const Coordinates& c = model.coordinates;
  if (c.transform.xyz || c.transform.to_stretch)
    throw std::runtime_error("gungho_model port: theta forcing is ported for native coordinates only");
  const auto g = ops::make_geometry(c);
  const FunctionSpace& wt = dtheta.fs();
  const auto dth = dtheta.data();
  const kernels::ConstData th = model.theta.data(), ex = fields(model).exner_in_wth.data(),
                           hwt = model.height_wth.data();
  const kernels::Dofmap map_wt = wt.dofmap();
  const int nlayers = wt.nlayers();
  const r_def kappa = s.kappa, scaling = s.gw.scaling_factor, radius = c.transform.scaled_radius;
  const r_def omega = s.omega, p_zero = s.p_zero;
  psy::for_each_cell(
      "theta_forcing", wt.mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        const int ipanel = static_cast<int>(g.panel_id(g.map_pid(cell, 0)));
        r_def coords[3] = {0.0, 0.0, 0.0};
        for (int df = 0; df < g.ndf_chi; ++df) {
          const int loc = g.map_chi(cell, df);
          coords[0] = coords[0] + g.chi1(loc) / g.ndf_chi;
          coords[1] = coords[1] + g.chi2(loc) / g.ndf_chi;
          coords[2] = coords[2] + g.chi3(loc) / g.ndf_chi;
        }
        // chi2llr (native, unrotated): alphabetar2llr
        r_def x, y, z, lon, lat, r;
        coords::alphabetar2xyz(coords[0], coords[1], coords[2] + radius, ipanel, x, y, z);
        idealised::xyz2llr(x, y, z, lon, lat, r);
        const int b = map_wt(cell, 0);
        const r_def exner0 = ex(b);
        const r_def cl = Kokkos::cos(lat), sl = Kokkos::sin(lat);
        // earth_like and shallow_hot_jupiter: the stratosphere level.
        // minloc gives a one-based index into the column, which the kernels
        // add to the column's first dof, so exner_strat is taken one level
        // above the level nearest z_strat (kept as in the Fortran).
        r_def z_strat = 0.0, sigma_strat = 0.0;
        if (kind == ThetaForcing::EarthLike || kind == ThetaForcing::ShallowHotJupiter) {
          z_strat = kind == ThetaForcing::EarthLike ? 1.2e4 : 2.0e6;
          int strat_loc = 1;
          r_def best = Kokkos::fabs(hwt(b) - z_strat);
          for (int k = 1; k <= nlayers; ++k) {
            const r_def d = Kokkos::fabs(hwt(b + k) - z_strat);
            if (d < best) {
              best = d;
              strat_loc = k + 1;
            }
          }
          const r_def exner_strat = ex(b + strat_loc);
          sigma_strat = idealised::fortran_real_pow(exner_strat / exner0, 1.0 / kappa);
        }
        for (int k = 0; k <= nlayers; ++k) {
          const r_def exner = ex(b + k);
          const r_def sigma = idealised::fortran_real_pow(exner / exner0, 1.0 / kappa);
          if (kind == ThetaForcing::DeepHotJupiter) {
            // deep_hot_jupiter_code
            const r_def height = hwt(b + k);
            const r_def t_night = dhj_side_temp(false, exner, height, p_zero, kappa);
            const r_def t_day = dhj_side_temp(true, exner, height, p_zero, kappa);
            r_def t_eq;
            if (lon >= -1.0 * PI / 2.0 && lon <= PI / 2.0)
              t_eq = idealised::fortran_real_pow(
                  fortran_powi(t_night, 4) + (fortran_powi(t_day, 2) + fortran_powi(t_night, 2)) * (t_day + t_night) *
                                                 (t_day - t_night) * Kokkos::cos(lon) * cl,
                  0.25);
            else
              t_eq = t_night;
            const r_def theta_eq = t_eq / exner;
            const r_def dtheta_dt = dhj_newton_frequency(height) * (theta_eq - th(b + k));
            dth(b + k) = dtheta_dt * dt;
          } else if (kind == ThetaForcing::HeldSuarez || kind == ThetaForcing::TidallyLockedEarth) {
            r_def theta_eq;
            if (kind == ThetaForcing::HeldSuarez) {
              const r_def a = hs_t_min / exner;
              const r_def e =
                  hs_t_surf - hs_dt_eq_pole * sl * sl - hs_static_stability * Kokkos::log(exner) * cl * cl / kappa;
              theta_eq = a > e ? a : e;
            } else {  // tidally_locked_earth_equilibrium_theta
              const r_def theta1 = 200.0 / exner;
              const r_def theta2 = 315.0 + 60.0 * Kokkos::cos(lon) * cl - 10.0 * (Kokkos::log(exner) / kappa) * cl * cl;
              theta_eq = theta1 > theta2 ? theta1 : theta2;
            }
            // held_suarez_newton_frequency
            const r_def sf0 = (sigma - hs_sigma_b) / (1.0 - hs_sigma_b);
            const r_def sigma_func = sf0 > 0.0 ? sf0 : 0.0;
            const r_def cl2 = cl * cl;
            r_def freq = hs_ka + (hs_ks - hs_ka) * sigma_func * (cl2 * cl2);
            freq = freq * scaling;
            dth(b + k) = -freq * (th(b + k) - theta_eq) * dt;
          } else {
            // earth_like / shallow_hot_jupiter equilibrium theta
            const bool earth = kind == ThetaForcing::EarthLike;
            const r_def t_surf = earth ? 288.0 : 1600.0, gamma_trop = earth ? 6.5e-3 : 2.0e-4;
            const r_def stab = earth ? 2.0 : 10.0;  // STATIC_STABILITY or TROP_TEMP_INCR
            const r_def dt_eq_pole = earth ? 60.0 : 300.0;
            const r_def layer_height = hwt(b + k);
            r_def beta_trop, t_vert;
            if (layer_height <= z_strat) {
              beta_trop = Kokkos::sin((PI * (sigma - sigma_strat)) / (2.0 * (1.0 - sigma_strat)));
              t_vert = t_surf - gamma_trop * (z_strat + (layer_height - z_strat) * 0.5) +
                       idealised::fortran_real_pow(
                           idealised::fortran_real_pow(gamma_trop * (layer_height - z_strat) * 0.5, 2.0) + stab * stab,
                           0.5);
            } else {
              beta_trop = 0.0;
              t_vert = t_surf - gamma_trop * z_strat + stab;
            }
            r_def theta_eq, freq;
            if (earth) {
              theta_eq = (t_vert + beta_trop * dt_eq_pole * ((1.0 / 3.0) - sl * sl)) / exner;
              freq = 1.0 / 1.296e6;  // 1 / TAU_NEWTON
            } else {
              theta_eq = (t_vert + beta_trop * dt_eq_pole * Kokkos::cos(lon) * cl) / exner;
              freq = omega / PI;
            }
            dth(b + k) = -freq * (th(b + k) - theta_eq) * dt;
          }
        }
      });
  dtheta.set_dirty();
}

// Port of held_suarez_fv_wind_code (cells to the first halo row) followed by
// du = du * dA: Rayleigh friction on the horizontal wind below sigma_b.
void held_suarez_wind(Model& model, const Field& du, const r_def dt) {
  const Settings& s = model.settings;
  PhysicsFields& f = fields(model);
  for (const Field* x : {&f.u_physics, &f.w2_rmultiplicity, &model.exner, &f.exner_in_wth}) ops::exchange_if_dirty(*x);
  builtins::setval_c(du, 0.0);
  const auto d = du.data();
  const kernels::ConstData u = f.u_physics.data(), rm = f.w2_rmultiplicity.data(), ex3 = model.exner.data(),
                           ext = f.exner_in_wth.data();
  const kernels::Dofmap map_w2 = du.fs().dofmap(), map_w3 = model.exner.fs().dofmap(),
                        map_wt = f.exner_in_wth.fs().dofmap();
  const int nlayers = du.fs().nlayers();
  const r_def kappa = s.kappa, scaling = s.gw.scaling_factor;
  const Mesh& mesh = du.fs().mesh();
  psy::for_each_cell_coloured(
      "held_suarez_fv_wind", mesh, mesh.last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        const r_def exner0 = ext(map_wt(cell, 0));
        for (int k = 0; k < nlayers; ++k) {
          const r_def sigma = idealised::fortran_real_pow(ex3(map_w3(cell, 0) + k) / exner0, 1.0 / kappa);
          const r_def sf0 = (sigma - hs_sigma_b) / (1.0 - hs_sigma_b);
          const r_def sigma_func = sf0 > 0.0 ? sf0 : 0.0;
          r_def damping = -hs_kf * sigma_func;
          damping = damping * scaling;
          for (int df = 0; df < 4; ++df) {
            const int i = map_w2(cell, df) + k;
            d(i) = d(i) + damping * u(i) * dt * rm(i);
          }
          d(map_w2(cell, 4) + k) = 0.0;
          d(map_w2(cell, 5) + k) = 0.0;
        }
      });
  du.set_dirty();
  builtins::inc_X_times_Y(du, f.da_at_w2);
}

// Port of moisture_conservation_alg for a dry model: the dry mass
// (compute_total_mass_alg, finite-element method: the sum of M3 rho) and the
// mass of each water species, which is exactly zero without moisture.
}  // namespace

void moisture_conservation(Model& model, const Field& rho, const std::string& stage) {
  const Field mass(rho.fs_ptr(), "mass"), ones(rho.fs_ptr(), "ones");
  ops::dg_matrix_vector(mass, rho, model.constants->mass_matrix(FsKind::W3));
  builtins::setval_c(ones, 1.0);
  const r_def total_dry = builtins::X_innerproduct_Y(mass, ones);  // sum_X
  log_event("Conservation: dry mass, " + stage + fortran_e(total_dry, 32, 12));
  for (int i = 1; i <= nummr; ++i) {
    char idx[8];
    std::snprintf(idx, sizeof idx, "%3d", i);
    log_event("Conservation: mass of water species" + std::string(idx) + ", " + stage + fortran_e(0.0, 32, 12));
  }
  log_event("Conservation: total water, " + stage + fortran_e(0.0, 32, 12));
}

namespace {

void require(const bool ok, const std::string& what) {
  if (!ok) throw std::runtime_error("gungho_model port: physics option not ported: " + what);
}

}  // namespace

// get_rmultiplicity_fv for W2 (physics.hpp).
Field w2_rmultiplicity_fv(Model& model) { return compute_w2_rmultiplicity(model); }

// Port of calc_dA_at_w2_code (get_dA_at_w2): the area of each face, dj times
// the length of the face normal in reference coordinates. Cells are visited
// in order up to the first halo row and each writes all its faces, so a
// shared face keeps the value of the later cell, as in the Fortran.
Field compute_da_at_w2(Model& model) { return compute_da_at_w2(model.coordinates, model.fs(FsKind::W2)); }
Field compute_da_at_w2(const Coordinates& c, const std::shared_ptr<const FunctionSpace>& w2) {
  const Field da(w2, "dA_at_w2");
  builtins::setval_c(da, 0.0);
  for (const Field& f : c.chi) ops::exchange_if_dirty(f);
  ops::exchange_if_dirty(c.panel_id);
  const auto g = ops::make_geometry(c);
  const FunctionSpace& wx = c.chi[0].fs();
  std::vector<std::array<r_def, 3>> nodes(w2->ndf());
  for (int df = 0; df < w2->ndf(); ++df) nodes[df] = w2->nodal_coords(df);
  const kernels::Basis basis = wx.basis_at(nodes, false), diff_basis = wx.basis_at(nodes, true);
  const auto d = da.data();
  const kernels::Dofmap map_w2 = w2->dofmap();
  const int nlayers = w2->nlayers();
  psy::for_each_cell_sequential(w2->mesh().last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
    const int ipanel = static_cast<int>(g.panel_id(g.map_pid(cell, 0)));
    r_def chi1_e[kernels::max_ndf_chi], chi2_e[kernels::max_ndf_chi], chi3_e[kernels::max_ndf_chi];
    for (int k = 0; k < nlayers; ++k) {
      for (int cdf = 0; cdf < g.ndf_chi; ++cdf) {
        chi1_e[cdf] = g.chi1(g.map_chi(cell, cdf) + k);
        chi2_e[cdf] = g.chi2(g.map_chi(cell, cdf) + k);
        chi3_e[cdf] = g.chi3(g.map_chi(cell, cdf) + k);
      }
      // W, S, E, N, B, T: the diagonal entry of inv(J) inv(J)^T normal to the face
      constexpr int normal[6] = {0, 1, 0, 1, 2, 2};
      for (int df = 0; df < 6; ++df) {
        r_def jac[3][3], dj, inv[3][3];
        coords::pointwise_coordinate_jacobian(g.transform, g.ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, basis, diff_basis,
                                              df, jac, dj);
        kernels::matrix_invert_3x3(jac, inv);
        const int i = normal[df];
        // MATMUL(jac_inv, TRANSPOSE(jac_inv)): fused multiply-adds in order
        // (measured on this machine, as for the untransposed product).
        r_def s = 0.0;
        for (int l = 0; l < 3; ++l) s = coords::matmul_step(s, inv[i][l], inv[i][l]);
        d(map_w2(cell, df) + k) = dj * Kokkos::sqrt(s);
      }
    }
  });
  da.set_dirty();
  return da;
}

void initialise_physics(Model& model) {
  const Settings& s = model.settings;
  const Settings::Physics& p = s.physics;
  require(p.unported.empty(), p.unported);
  require(p.cloud == "none" || p.cloud == "evap_condense" || (p.cloud == "um" && p.um_physics), "cloud='" + p.cloud + "'");
  require(p.cloud != "evap_condense" || p.evap_condense_placement == "fast",
          "evap_condense_placement='" + p.evap_condense_placement + "'");
  require(p.cloud != "evap_condense" || s.moisture_formulation != "dry", "evap_condense with dry dynamics");
  require(p.sample_physics_scalars || !s.smagorinsky.on, "sample_physics_scalars=.false. with Smagorinsky mixing");

  model.physics = std::make_shared<PhysicsFields>();
  PhysicsFields& f = *model.physics;
  f.exner_in_wth = Field(model.fs(FsKind::Wtheta), "exner_in_wth");
  f.theta_star = Field(model.fs(FsKind::Wtheta), "theta_star");
  f.u_star = Field(model.fs(FsKind::W2), "u_star");
  f.u_in_w3 = Field(model.fs(FsKind::W3), "u_in_w3");
  f.v_in_w3 = Field(model.fs(FsKind::W3), "v_in_w3");
  f.w_in_w3 = Field(model.fs(FsKind::W3), "w_in_w3");
  f.u_in_w2h = Field(model.fs(FsKind::W2H), "u_in_w2h");
  f.v_in_w2h = Field(model.fs(FsKind::W2H), "v_in_w2h");
  f.w_in_wth = Field(model.fs(FsKind::Wtheta), "w_in_wth");
  f.u_physics = Field(model.fs(FsKind::W2), "u_physics");
  builtins::setval_c(f.u_physics, 0.0);
  f.da_at_w2 = compute_da_at_w2(model);
  f.w2_rmultiplicity = compute_w2_rmultiplicity(model);
  if (s.smagorinsky.on) {
    f.rho_in_wth = Field(model.fs(FsKind::Wtheta), "rho_in_wth");
    f.shear = Field(model.fs(FsKind::Wtheta), "shear");
    f.visc_h = Field(model.fs(FsKind::Wtheta), "visc_h");
    f.visc_m = Field(model.fs(FsKind::Wtheta), "visc_m");
    for (const Field* g : {&f.rho_in_wth, &f.shear, &f.visc_h, &f.visc_m}) builtins::setval_c(*g, 0.0);
  }
  for (const Field* g : {&f.exner_in_wth, &f.theta_star, &f.u_star, &f.u_in_w3, &f.v_in_w3, &f.w_in_w3,
                         &f.u_in_w2h, &f.v_in_w2h, &f.w_in_wth})
    builtins::setval_c(*g, 0.0);

  if (p.zero_w2v_wind) {
    // set_any_dof_alg(u, T, 0): the top face of every cell (cells to the
    // first halo row).
    const auto u = model.u.data();
    const kernels::Dofmap map = model.u.fs().dofmap();
    const int nlayers = model.u.fs().nlayers();
    psy::for_each_cell(
        "set_any_dof", model.u.fs().mesh().last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
          for (int k = 0; k < nlayers; ++k) u(map(cell, 5) + k) = 0.0;
        });
    model.u.set_dirty();
  }
  if (p.um_physics) {
    model.atm = std::make_shared<AtmPhysics>(model, model.config_path);
    model.atm->initialise();
  }
  map_physics_fields(model);
}

void map_physics_fields(Model& model) {
  PhysicsFields& f = fields(model);
  // theta_in_w3, rho_in_wth and the wet densities are not used by any
  // ported scheme, so only exner_in_wth is mapped.
  const Settings::Physics& p = model.settings.physics;
  if (p.sample_physics_scalars) {
    if (model.settings.smagorinsky.on) sample_w3_to_wtheta(model, f.rho_in_wth, model.rho);
    sample_w3_to_wtheta(model, f.exner_in_wth, model.exner);
  } else {
    galerkin_project_scalar(model, f.exner_in_wth, model.exner);
  }
  if (p.sample_physics_winds)
    map_physics_winds(model, f.u_in_w3, f.v_in_w3, f.w_in_w3, model.u);
  else
    galerkin_project_wind(model, f.u_in_w3, f.v_in_w3, f.w_in_w3, model.u);
  split_wind(model, f.u_in_w2h, f.v_in_w2h, f.w_in_wth, model.u);
  builtins::X_divideby_Y(f.u_physics, model.u, f.da_at_w2);
  print_field_stats(model, f.u_in_w3, "u_in_w3", LogLevel::Info, -150.0, 150.0);
  print_field_stats(model, f.v_in_w3, "v_in_w3", LogLevel::Info, -100.0, 100.0);
  print_field_stats(model, f.w_in_wth, "w_in_wth", LogLevel::Info, -10.0, 10.0);
  if (model.settings.smagorinsky.on) {
    log_event("Calculate 3D shear", LogLevel::Debug);
    smagorinsky_shear(model, f.shear, f.u_physics);
  }
  if (model.atm) model.atm->map_physics_fields();
}

namespace {
// The outer iteration fast_physics is on: the stepper calls it once per outer iteration, after one slow_physics a step.
int fast_physics_outer = 0;
}  // namespace

void slow_physics(Model& model, const Field& du, const Field& dtheta, const std::array<Field, nummr>& mr) {
  const Settings::Physics& p = model.settings.physics;
  fast_physics_outer = 0;
  if (p.write_conservation_diag) moisture_conservation(model, model.rho, "Before slow");
  builtins::setval_c(dtheta, 0.0);
  builtins::setval_c(du, 0.0);
  if (p.um_physics) {
    model.atm->slow_physics(du, dtheta, mr);
  } else if (p.external_forcing) {
    const r_def time_now = static_cast<r_def>(model.timestep) * model.settings.dt;
    // Relaxation (and the profile forcings) collect their increments in
    // dtheta_forcing and dmv_forcing, which start at zero.
    const Field dtheta_relax_forcing(dtheta.fs_ptr(), "dtheta_forcing");
    if (p.theta_relaxation) builtins::setval_c(dtheta_relax_forcing, 0.0);
    if (p.theta_forcing == "temp_tend") {
      const Field dtheta_forcing(dtheta.fs_ptr(), "dtheta_forcing");
      builtins::setval_c(dtheta_forcing, 0.0);
      temp_tend_profile(model, dtheta_forcing, fields(model).exner_in_wth, time_now);
      builtins::inc_X_plus_Y(dtheta, dtheta_forcing);
    } else if (p.theta_forcing != "none") {
      ThetaForcing kind = ThetaForcing::HeldSuarez;
      if (p.theta_forcing == "held_suarez") {
        log_event("slow_physics: Running Held-Suarez theta forcing");
      } else if (p.theta_forcing == "earth_like") {
        log_event("slow_physics: Running Earth-Like theta forcing");
        kind = ThetaForcing::EarthLike;
      } else if (p.theta_forcing == "tidally_locked_earth") {
        log_event("slow_physics: Running TLE theta forcing");
        kind = ThetaForcing::TidallyLockedEarth;
      } else if (p.theta_forcing == "shallow_hot_jupiter") {
        log_event("slow_physics: Running shallow hot Jupiter theta forcing");
        kind = ThetaForcing::ShallowHotJupiter;
      } else {
        log_event("slow_physics: Running deep hot Jupiter theta forcing");
        kind = ThetaForcing::DeepHotJupiter;
      }
      const Field dtheta_forcing(dtheta.fs_ptr(), "dtheta_forcing");
      builtins::setval_c(dtheta_forcing, 0.0);
      theta_forcing(model, dtheta_forcing, model.settings.dt, kind);
      builtins::inc_X_plus_Y(dtheta, dtheta_forcing);
    }
    if (p.theta_relaxation) {
      if (p.theta_forcing != "none")
        throw std::runtime_error("gungho_model port: theta relaxation with a theta forcing is not ported");
      theta_relax(model, dtheta_relax_forcing, model.theta, time_now);
      builtins::inc_X_plus_Y(dtheta, dtheta_relax_forcing);
    }
    // The wind increments of external_forcing_alg: each scheme that runs
    // writes du_forcing (the geostrophic forcing overwrites it, as in LFRic).
    const Field du_forcing(du.fs_ptr(), "du_forcing");
    bool wind_forcing_done = false;
    if (p.wind_forcing == "held_suarez") {
      log_event("slow_physics: Running Held-Suarez wind forcing");
      held_suarez_wind(model, du_forcing, model.settings.dt);
      wind_forcing_done = true;
    } else if (p.wind_forcing == "profile") {
      wind_forcing_profile(model, du_forcing, time_now);
      wind_forcing_done = true;
    }
    if (p.wind_relaxation) {
      if (!wind_forcing_done) builtins::setval_c(du_forcing, 0.0);
      wind_relax(model, du_forcing, model.u, time_now);
      wind_forcing_done = true;
    }
    if (p.geostrophic_forcing) {
      if (!wind_forcing_done) builtins::setval_c(du_forcing, 0.0);
      geostrophic_forcing(model, du_forcing, time_now);
      wind_forcing_done = true;
    }
    if (wind_forcing_done) builtins::inc_X_plus_Y(du, du_forcing);
    if (p.vapour_forcing_kind == "profile" || p.vapour_relaxation) {
      const Field dmv_forcing(mr[imr_v].fs_ptr(), "dmv_forcing");
      builtins::setval_c(dmv_forcing, 0.0);
      if (p.vapour_forcing_kind == "profile") vapour_forcing_profile(model, dmv_forcing, time_now);
      if (p.vapour_relaxation) vapour_relax(model, dmv_forcing, model.mr[imr_v], time_now);
      builtins::inc_X_plus_Y(mr[imr_v], dmv_forcing);
    }
  }
  print_field_stats(model, dtheta, "dtheta slow", LogLevel::Info, -20.0, 20.0);
  if (model.settings.moisture_formulation != "dry")
    for (const Field& m : mr) enforce_lower_bound(m, 0.0);
}

void calc_phys_predictors_no_dynamics(Model& model, const Bundle& state_after_slow) {
  PhysicsFields& f = fields(model);
  builtins::setval_X(f.theta_star, state_after_slow[igh_t]);
  builtins::setval_X(f.u_star, state_after_slow[igh_u]);
}

void calc_phys_predictors(Model& model, const Bundle& rhs_np1, const Bundle& rhs_adv, const Bundle& rhs_n,
                          const Bundle& state) {
  PhysicsFields& f = fields(model);
  FemConstants& c = *model.constants;
  // theta_star = M^-1 (rhs_adv + rhs_n), with the lowest-order Wtheta mass
  // matrix solved directly (operator_tri_solve_kernel).
  const Field dtheta(rhs_adv[igh_t].fs_ptr(), "dtheta");
  builtins::X_plus_Y(dtheta, rhs_adv[igh_t], rhs_n[igh_t]);
  operator_tri_solve(f.theta_star, dtheta, c.mass_matrix(FsKind::Wtheta));
  // u_star = u + M^-1 (rhs_n - rhs_np1 + rhs_adv).
  const Field du(rhs_adv[igh_u].fs_ptr(), "du"), rhsu_np1(rhs_adv[igh_u].fs_ptr(), "rhsu_np1");
  builtins::setval_c(du, 0.0);
  builtins::aX_plus_Y(rhsu_np1, -1.0, rhs_np1[igh_u], rhs_n[igh_u]);
  builtins::X_plus_Y(rhsu_np1, rhsu_np1, rhs_adv[igh_u]);
  if (model.settings.horizontal_physics_predictor) hori_mass_matrix_solver_alg(model, du, rhsu_np1, nullptr);
  else mass_matrix_solver_alg(c, model.settings.solver, du, rhsu_np1);
  builtins::X_plus_Y(f.u_star, du, state[igh_u]);
}

void fast_physics(Model& model, const Field& du, const Field& dtheta) {
  const Settings& s = model.settings;
  PhysicsFields& f = fields(model);
  if (s.physics.um_physics) {
    model.atm->fast_physics(du, dtheta, f.theta_star, f.u_star, ++fast_physics_outer);
    print_field_stats(model, dtheta, "dtheta fast", LogLevel::Info, -20.0, 20.0);
    for (const Field& m : model.mr) enforce_lower_bound(m, 0.0);
    return;
  }
  const Field theta_latest(f.theta_star.fs_ptr(), "theta_latest"), u_latest(f.u_star.fs_ptr(), "u_latest");
  builtins::setval_X(theta_latest, f.theta_star);
  builtins::setval_X(u_latest, f.u_star);
  if (s.physics.cloud == "evap_condense") {
    const Field dtheta_cld(dtheta.fs_ptr(), "dtheta_cld"), dmr_v(model.mr[imr_v].fs_ptr(), "dmr_v"),
        dmr_cl(model.mr[imr_cl].fs_ptr(), "dmr_cl");
    const r_def Rd = s.rd, cp = s.cp, p_zero = s.p_zero;
    const r_def Rv = s.theta_moist_source ? gas_constant_h2o : 0.0;
    const r_def cpv = s.theta_moist_source ? 1850.0 : 0.0;  // heat_capacity_h2o_vapour
    const r_def cl = s.theta_moist_source ? 4180.0 : 0.0;   // heat_capacity_h2o
    const auto ti = dtheta_cld.data(), mvi = dmr_v.data(), mci = dmr_cl.data();
    const kernels::ConstData tn = theta_latest.data(), mv = model.mr[imr_v].data(), mc = model.mr[imr_cl].data(),
                             ex = f.exner_in_wth.data();
    psy::for_each_dof(
        "evap_condense", dtheta_cld.fs().last_dof_annexed(), KOKKOS_LAMBDA(const int df) {
          evap_condense_code(ti(df), tn(df), mvi(df), mci(df), mv(df), mc(df), ex(df), Rd, Rv, cp, cpv, cl, p_zero);
        });
    for (const Field* g : {&dtheta_cld, &dmr_v, &dmr_cl}) g->set_dirty();
    builtins::inc_X_plus_Y(theta_latest, dtheta_cld);
    builtins::inc_X_plus_Y(model.mr[imr_v], dmr_v);
    builtins::inc_X_plus_Y(model.mr[imr_cl], dmr_cl);
  }
  builtins::X_minus_Y(dtheta, theta_latest, f.theta_star);
  builtins::X_minus_Y(du, u_latest, f.u_star);
  print_field_stats(model, dtheta, "dtheta fast", LogLevel::Info, -20.0, 20.0);
  if (s.moisture_formulation != "dry")
    for (const Field& m : model.mr) enforce_lower_bound(m, 0.0);
}

// map_physics_winds (the sampled winds at cell centres) for the algorithms of the UM physics.
void map_physics_winds_of(Model& model, const Field& u1, const Field& u2, const Field& u3, const Field& wind) {
  map_physics_winds(model, u1, u2, u3, wind);
}

}  // namespace gungho_model
