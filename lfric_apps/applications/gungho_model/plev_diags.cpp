// The diagnostics on pressure and potential temperature levels, from the fields of the end of the step: rh_diag_alg's relative humidities on pressure
// levels, pres_lev_diags_alg, the three of aviation_diags_alg made from the geopotential heights and its horizontal wind divergence, plev__xi3 of
// write_vorticity_diagnostic, and pv_surface_diags_alg. The levels are the values of the XML's axes (axis_def_plev.xml).
#include <array>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <Kokkos_Core.hpp>

#include "applications/gungho_model/atm_physics.hpp"
#include "applications/gungho_model/column_physics.hpp"
#include "applications/gungho_model/ffsl.hpp"
#include "applications/gungho_model/physics.hpp"
#include "applications/gungho_model/smagorinsky_kernels.hpp"
#include "applications/gungho_model/vorticity_diags.hpp"
#include "components/science/builtins.hpp"
#include "components/science/operators.hpp"
#include "infrastructure/psy.hpp"
#include "interfaces/physics_schemes_interface/kernel/pres_lev_diags.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"

namespace gungho_model {

namespace {

using atm::Fld;

std::size_t base(const Fld& f, const int c) { return static_cast<std::size_t>(f.fs->dofmap_host(c, 0)) * static_cast<std::size_t>(f.ndata); }

std::vector<double> exner_of(const std::vector<double>& plevs, const double p_zero, const double kappa) {
  std::vector<double> ex(plevs.size());
  for (std::size_t i = 0; i < ex.size(); ++i) ex[i] = std::pow(plevs[i] / p_zero, kappa);
  return ex;
}

}  // namespace

// A zero field of n values on the 2D mesh
Fld AtmPhysics::blank_levels(const std::size_t n) const {
  Fld f = blank("2d");
  f.ndata = static_cast<int>(n);
  f.r.assign(f.r.size() * n, 0.0);
  return f;
}

// invoke_pres_interp_kernel_type
Fld AtmPhysics::on_pressure_levels(const Fld& data, const Fld& exner, const std::vector<double>& levels) const {
  Fld out = blank_levels(levels.size());
  const int n = data.ndf == 1 ? store.nlayers : store.nlayers + 1;
  for (int c = 0; c < store.nowned; ++c)
    for (std::size_t k = 0; k < levels.size(); ++k)
      out.r[base(out, c) + k] = lfric::physics::pres_interp(n, &data.r[base(data, c)], &exner.r[base(exner, c)], levels[k]);
  return out;
}

void AtmPhysics::pressure_level_diagnostics() {
  namespace ph = lfric::physics;
  namespace pc = lfric::physics::planet_constants_mod;
  const auto wanted = [&](const char* id) { return diagnostic_requested(id); };
  static const char* const ids[] = {
      "plev__rh_water", "plev__rh_ice", "plev__rh_ice_clim", "plev__heaviside", "plev__temp", "plev__temp_clim", "plev__thetaw", "plev__u", "plev__u_clim",
      "plev__v", "plev__v_clim", "plev__w", "plev__w_clim", "plev__omega_clim", "plev__mv_clim", "plev__qv_clim", "plev__geopot", "plev__geopot_clim",
      "aviation__geopot_thickness_850", "aviation__geopot_thickness_500", "aviation__snow_probability"};
  bool any = false;
  for (const char* id : ids) any = any || wanted(id);
  if (!any) return;

  pc::init(nml_);
  Model& m = model_;
  const Settings& s = m.settings;
  const PhysicsFields& p = *m.physics;
  const int nl = store.nlayers;
  const double ex_power = (pc::cp * 0.0065) / pc::g;  // (planet_constants_mod, lapse 0.0065)
  const std::vector<double> plevs = m.output->axis_values("pressure_levels"), ex = exner_of(plevs, s.p_zero, s.kappa);
  const std::size_t nplev = plevs.size();
  const auto wtheta = [&](const lfric::Field& f) { Fld x = blank("wtheta"); atm::import_field(x, f, store.ncells); return x; };
  const auto w3 = [&](const lfric::Field& f) { Fld x = blank("w3"); atm::import_field(x, f, store.ncells); return x; };
  const Fld& exner_wth = store["exner_in_wth"];
  const Fld theta = wtheta(m.theta), exner_w3 = w3(m.exner);
  const auto z_wth = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), m.height_wth.data());

  // invoke_heaviside_kernel_type: zero below the lowest level and above the model's top
  const auto heaviside = [&](Fld& f) {
    for (int c = 0; c < store.nowned; ++c)
      for (std::size_t k = 0; k < nplev; ++k)
        if (ph::outside_model(nl, &exner_wth.r[base(exner_wth, c)], ex[k])) f.r[base(f, c) + k] = 0.0;
  };
  // the field on the levels, and under a second id zero outside the model
  const auto write_both = [&](Fld& f, const char* id, const char* clim) {
    if (id) write_diagnostic(id, f, store);
    if (clim && wanted(clim)) {
      heaviside(f);
      write_diagnostic(clim, f, store);
    }
  };

  // rh_diag_alg
  if (wanted("plev__rh_water")) {
    Fld f = on_pressure_levels(relative_humidity(true), exner_wth, ex);
    write_both(f, "plev__rh_water", nullptr);
  }
  if (wanted("plev__rh_ice") || wanted("plev__rh_ice_clim")) {
    Fld f = on_pressure_levels(relative_humidity(false), exner_wth, ex);
    write_both(f, "plev__rh_ice", "plev__rh_ice_clim");
  }

  // pres_lev_diags_alg
  if (wanted("plev__heaviside")) {
    Fld f = blank_levels(nplev);
    for (double& x : f.r) x = 1.0;
    write_both(f, nullptr, "plev__heaviside");
  }
  const bool thetaw = wanted("plev__thetaw");
  Fld plev_temp;
  if (thetaw || wanted("plev__temp") || wanted("plev__temp_clim")) {
    Fld temp = theta;
    for (std::size_t i = 0; i < temp.r.size(); ++i) temp.r[i] = theta.r[i] * exner_wth.r[i];
    plev_temp = blank_levels(nplev);
    for (int c = 0; c < store.nowned; ++c) {
      const std::size_t w = base(temp, c);
      for (std::size_t k = 0; k < nplev; ++k)
        plev_temp.r[base(plev_temp, c) + k] = ph::temp_on_pres(nl, &temp.r[w], &exner_wth.r[w], &z_wth(w), ex[k], ex_power);
    }
    // (With plev__temp_clim the Fortran's plev__thetaw below is made from the temperatures that are zero outside the model: it keeps a copy of the others,
    // plev_temp_save, and does not use it.)
    write_both(plev_temp, "plev__temp", "plev__temp_clim");
  }
  const struct { const char *id, *clim; const lfric::Field* field; bool half; } winds[] = {{"plev__u", "plev__u_clim", &p.u_in_w3, true},
                                                                                       {"plev__v", "plev__v_clim", &p.v_in_w3, true},
                                                                                       {"plev__w", "plev__w_clim", &p.w_in_wth, false}};
  for (const auto& x : winds) {
    if (!wanted(x.id) && !wanted(x.clim)) continue;
    Fld f = on_pressure_levels(x.half ? w3(*x.field) : wtheta(*x.field), x.half ? exner_w3 : exner_wth, ex);
    write_both(f, x.id, x.clim);
  }
  if (wanted("plev__omega_clim")) {
    Fld omega = wtheta(p.w_in_wth);
    const Fld& wetrho = store["wetrho_in_wth"];
    const double minus_g = -s.gravity;
    for (std::size_t i = 0; i < omega.r.size(); ++i) omega.r[i] = minus_g * (omega.r[i] * wetrho.r[i]);
    Fld f = on_pressure_levels(omega, exner_wth, ex);
    write_both(f, nullptr, "plev__omega_clim");
  }
  if (wanted("plev__mv_clim")) {
    Fld f = on_pressure_levels(wtheta(m.mr[imr_v]), exner_wth, ex);
    write_both(f, nullptr, "plev__mv_clim");
  }
  if (thetaw || wanted("plev__qv_clim")) {
    Fld qv = wtheta(m.mr[imr_v]);
    const Fld mass = wtheta(m.moist_dyn[total_mass]);
    for (std::size_t i = 0; i < qv.r.size(); ++i) qv.r[i] = qv.r[i] / mass.r[i];
    Fld plev_qv = on_pressure_levels(qv, exner_wth, ex);
    if (thetaw) {
      Fld f = blank_levels(nplev);
      for (int c = 0; c < store.nowned; ++c)
        for (std::size_t k = 0; k < nplev; ++k) {
          const std::size_t i = base(f, c) + k;
          f.r[i] = ph::wet_bulb_potential_temperature(plev_temp.r[i], plev_qv.r[i], plevs[k]);
        }
      write_diagnostic("plev__thetaw", f, store);
    }
    write_both(plev_qv, nullptr, "plev__qv_clim");
  }

  const bool thick_850 = wanted("aviation__geopot_thickness_850"), thick_500 = wanted("aviation__geopot_thickness_500"),
             snow = wanted("aviation__snow_probability");
  if (!(wanted("plev__geopot") || wanted("plev__geopot_clim") || thick_850 || thick_500 || snow)) return;
  const Fld geopotential = w3(get_geopotential(m));
  const bool shallow = nml_.get_logical("formulation", "shallow", false);
  Fld geopot = blank_levels(nplev);
  for (int c = 0; c < store.nowned; ++c) {
    const std::size_t w = base(theta, c), h = base(exner_w3, c);
    for (std::size_t k = 0; k < nplev; ++k)
      geopot.r[base(geopot, c) + k] = ph::geo_on_pres(nl, &geopotential.r[h], &exner_w3.r[h], &theta.r[w], &z_wth(w), &exner_wth.r[w], ex[k], s.cp,
                                                      s.gravity, s.planet_radius, ex_power, shallow);
  }
  // (as in the Fortran, plev__geopot_clim's zeros are in what the thicknesses are made from)
  write_both(geopot, "plev__geopot", "plev__geopot_clim");

  // from_plev_geopot (aviation_diags_alg)
  if (!(thick_850 || thick_500 || snow)) return;
  const auto level = [&](const double pressure, const bool needed) {
    int found = -1;
    for (std::size_t k = 0; k < nplev; ++k)
      if (std::fabs(plevs[k] - pressure) < 0.1) found = static_cast<int>(k);
    if (needed && found == -1)
      throw std::runtime_error("the aviation diagnostics need the pressure level " + std::to_string(static_cast<int>(pressure / 100.0)) + " hPa in the axis pressure_levels");
    return static_cast<std::size_t>(found);
  };
  const std::size_t i1000 = level(100000.0, true), i850 = level(85000.0, thick_850 || snow), i500 = level(50000.0, thick_500);
  const auto made = [&](const char* id, auto&& value) {
    if (!wanted(id)) return;
    Fld f = blank("2d");
    for (int c = 0; c < store.nowned; ++c) f.r[base(f, c)] = value(&geopot.r[base(geopot, c)]);
    write_diagnostic(id, f, store);
  };
  made("aviation__geopot_thickness_850", [&](const double* g) { return g[i850] - g[i1000]; });
  made("aviation__geopot_thickness_500", [&](const double* g) { return g[i500] - g[i1000]; });
  made("aviation__snow_probability", [&](const double* g) { return ph::snow_probability(g[i1000], g[i850]); });
}

// write_horizontal_divergence_diagnostic, plev__xi3 and the potential vorticity's
void AtmPhysics::vorticity_and_divergence_diagnostics() {
  using lfric::Field;
  using lfric::FsKind;
  Model& m = model_;
  const Settings& s = m.settings;
  const auto w3 = [&](const Field& f) { Fld x = blank("w3"); atm::import_field(x, f, store.ncells); return x; };

  const bool xi3 = diagnostic_requested("plev__xi3"), divergence = diagnostic_requested("aviation__uv_wind_divergence");
  if (xi3 || divergence) {
    const std::vector<double> ex = exner_of(m.output->axis_values("pressure_levels_xi3"), s.p_zero, s.kappa);
    const Fld exner = w3(m.exner);
    if (xi3) write_diagnostic("plev__xi3", on_pressure_levels(w3(projected_vorticity(m, m.u)[2]), exner, ex), store);
    if (divergence) {
      if (m.k_h != 0 || m.k_v != 0) throw std::runtime_error("gungho_model port: aviation__uv_wind_divergence is ported at lowest order only");
      lfric::FemConstants& cst = *m.constants;
      if (!im3_div_h_) {  // get_directional_im3_div_r_tran, horizontal
        const lfric::Operator div_h(m.fs(FsKind::W3), m.fs(FsKind::W2H), "div_h");
        lfric::ops::compute_div_operator(div_h, m.coordinates, cst.quadrature());
        im3_div_h_ = std::make_shared<lfric::Operator>(m.fs(FsKind::W3), m.fs(FsKind::W2H), "im3_div_h");
        lfric::ops::operator_x_times_y(*im3_div_h_, cst.inverse_mass_matrix_w3(), div_h);
      }
      const Field wind_h(m.fs(FsKind::W2H), "wind_h"), wind_v(m.fs(FsKind::W2V), "wind_v"), div(m.fs(FsKind::W3), "div_ml");
      split_w2_field(m, wind_h, wind_v, m.u);
      lfric::ops::dg_matrix_vector(div, wind_h, *im3_div_h_);
      lfric::builtins::inc_a_times_X(1.0e6, div);
      write_diagnostic("aviation__uv_wind_divergence", on_pressure_levels(w3(div), exner, ex), store);
    }
  }

  const bool plev_pv = diagnostic_requested("plev__pv"), pv_on_theta = diagnostic_requested("processed__pv_on_theta_levs"),
             theta_on_pv2 = diagnostic_requested("processed__theta_on_pv2");
  if (!(plev_pv || pv_on_theta || theta_on_pv2)) return;
  const Fld pv = w3(potential_vorticity(m, m.u, m.theta, m.rho));
  if (plev_pv)
    write_diagnostic("plev__pv", on_pressure_levels(pv, w3(m.exner), exner_of(m.output->axis_values("pressure_levels"), s.p_zero, s.kappa)), store);
  if (!pv_on_theta && !theta_on_pv2) return;
  // pv_surface_diags_alg, with map_physics_fields_alg's theta_in_w3
  const Field theta_w3(m.fs(FsKind::W3), "theta_in_w3");
  if (s.physics.sample_physics_scalars)
    lfric::psy::invoke(smag::sample_wtheta_to_w3_kernel{}, theta_w3, m.theta);
  else
    galerkin_project_scalar(m, theta_w3, m.theta);
  const Fld theta = w3(theta_w3);
  const auto levels = [&](const char* id, const Fld& data, const Fld& coord, const std::vector<double>& targets, const bool cubic) {
    Fld out = blank_levels(targets.size());
    for (int c = 0; c < store.nowned; ++c)
      for (std::size_t k = 0; k < targets.size(); ++k)
        out.r[base(out, c) + k] = lfric::physics::level_interp_mdi(store.nlayers, &data.r[base(data, c)], &coord.r[base(coord, c)], targets[k], cubic);
    write_diagnostic(id, out, store);
  };
  if (pv_on_theta) levels("processed__pv_on_theta_levs", pv, theta, m.output->axis_values("theta_levels"), true);
  if (theta_on_pv2) {
    Fld mod_pv = pv;
    for (double& x : mod_pv.r) {
      x = x * x;
      x = std::pow(x, 0.5);
    }
    levels("processed__theta_on_pv2", theta, mod_pv, {2.0e-6}, false);
  }
}

}  // namespace gungho_model
