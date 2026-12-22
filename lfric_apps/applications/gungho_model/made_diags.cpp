// The diagnostics the Fortran makes, where it sends its plain fields, from fields it has: averages over the surface tiles
// (sci_weighted_ave_kernel in jules_imp_diags_mod, jules_soil_diags_mod, jules_snow_diags_mod, jules_seaice_diags_mod), net and diffuse
// radiative fluxes (radiation_diags_mod), and column totals and strong ascent (diagnostic_alg_mod). Each is made only when a file takes it at this
// step (init_diag).
#include <string>
#include <vector>

#include "applications/gungho_model/atm_physics.hpp"
#include "applications/gungho_model/column_physics.hpp"
#include "applications/gungho_model/energy_correction.hpp"
#include "applications/gungho_model/energy_correction_kernels.hpp"
#include "applications/gungho_model/physics.hpp"
#include "applications/gungho_model/smagorinsky_kernels.hpp"
#include "components/science/builtins.hpp"
#include "infrastructure/psy.hpp"
#include "interfaces/jules_interface/modules/jules_control_init_mod.hpp"

namespace gungho_model {

namespace {

using atm::Fld;
namespace jc = lfric::physics::jules_control_init_mod;

std::size_t base(const Fld& f, const int c) { return static_cast<std::size_t>(f.fs->dofmap_host(c, 0)) * static_cast<std::size_t>(f.ndata); }

// weighted_ave_code: the average over num_data values from start_ind (one-based) of a cell. A null `weight` is a field of ones.
double weighted_ave(const Fld& data, const Fld* weight, const int start_ind, const int num_data, const int c) {
  const std::size_t d = base(data, c), w = weight ? base(*weight, c) : 0;
  const auto weight_of = [&](const int i) { return weight ? weight->r[w + static_cast<std::size_t>(i)] : 1.0; };
  double total_weight = 0.0, ave = 0.0;
  for (int i = start_ind - 1; i <= start_ind + num_data - 2; ++i) total_weight = total_weight + weight_of(i);
  for (int i = start_ind - 1; i <= start_ind + num_data - 2; ++i)
    if (weight_of(i) > 0.0) ave = ave + data.r[d + static_cast<std::size_t>(i)] * weight_of(i) / total_weight;
  return ave;
}

}  // namespace

// The made diagnostics of a site of diagnostic_table.inc: those with an empty field name there
void AtmPhysics::write_made_fields(const std::string& site) {
  const auto twod = [&]() {
    Fld f = store["zh"];  // (a field of one value a column)
    f.name = "made";
    return f;
  };
  const auto average = [&](const char* id, const char* data, const Fld* weight, const int start_ind, const int num_data, const double factor) {
    if (!diagnostic_requested(id)) return;
    Fld out = twod();
    for (int c = 0; c < store.nowned; ++c) {
      out.r[base(out, c)] = weighted_ave(store[data], weight, start_ind, num_data, c);
      if (factor != 1.0) out.r[base(out, c)] = factor * out.r[base(out, c)];  // (inc_a_times_X)
    }
    write_diagnostic(id, out, store);
  };

  if (site == "jules_imp_2") {
    const Fld& frac = store["tile_fraction"];
    average("surface__grid_surface_temperature", "tile_temperature", &frac, 1, jc::n_surf_tile, 1.0);
    average("surface__land_surface_temperature", "tile_temperature", &frac, 1, jc::n_land_tile, 1.0);
    average("surface__sea_ice_surface_temperature", "tile_temperature", &frac, jc::first_sea_ice_tile, jc::n_sea_ice_tile, 1.0);
    average("surface__land_mean_heat_flux", "tile_heat_flux", &frac, 1, jc::n_land_tile, 1.0);
    average("surface__ssi_mean_heat_flux", "tile_heat_flux", &frac, jc::first_sea_tile, jc::n_ssi_tile, 1.0);
    average("surface__grid_canopy_evap", "canopy_evap", &frac, 1, jc::n_surf_tile, 1.0);
    average("surface__grid_sublimation", "snowice_sublimation", &frac, 1, jc::n_surf_tile, 1.0);
    average("surface__grid_latent_heat", "latent_heat", &frac, 1, jc::n_surf_tile, 1.0);
    average("surface__land_mean_latent_heat", "latent_heat", &frac, 1, jc::n_land_tile, 1.0);
    average("surface__ssi_mean_latent_heat", "latent_heat", &frac, jc::first_sea_tile, jc::n_ssi_tile, 1.0);
  } else if (site == "jules_extra") {
    const Fld& frac = store["tile_fraction"];
    average("snow__grid_snowmelt", "snowice_melt", &frac, 1, jc::n_land_tile, 1.0);
    average("surface__grid_canopy_water", "canopy_water", &frac, 1, jc::n_land_tile, 1.0);
    average("surface__grid_throughfall", "throughfall", &frac, 1, jc::n_land_tile, 1.0);
    // output_diags_for_jules_seaice
    const bool thickness = diagnostic_requested("seaice__ice_mean_thickness"), temperature = diagnostic_requested("seaice__ice_mean_temperature");
    if (thickness || temperature || diagnostic_requested("seaice__sea_ice_fraction")) {
      Fld ice = store["sea_ice_thickness"];  // (multi_extract_kernel: the sea ice tiles' fractions)
      ice.name = "made";
      for (int c = 0; c < store.nowned; ++c)
        for (int i = 0; i < jc::n_sea_ice_tile; ++i)
          ice.r[base(ice, c) + static_cast<std::size_t>(i)] = frac.r[base(frac, c) + static_cast<std::size_t>(jc::first_sea_ice_tile - 1 + i)];
      write_diagnostic("seaice__sea_ice_fraction", ice, store);
      average("seaice__ice_mean_thickness", "sea_ice_thickness", &ice, 1, jc::n_sea_ice_tile, 1.0);
      average("seaice__ice_mean_temperature", "sea_ice_temperature", &ice, 1, jc::n_sea_ice_tile, 1.0);
    }
    average("surface__sea_ice_tile", "tile_fraction", nullptr, jc::first_sea_ice_tile, jc::n_sea_ice_tile, static_cast<double>(jc::n_sea_ice_tile));
    average("seaice__ssi_mean_topmelt_heat_flux", "snowice_melt", &frac, jc::first_sea_tile, jc::n_ssi_tile, 0.334e6);  // (latent_heat_h2o_fusion)
  } else if (site == "radiation") {
    const struct { const char *id, *x, *y; } differences[] = {
        {"radiation__sw_net_surf", "sw_down_surf", "sw_up_surf"},
        {"radiation__lw_net_surf", "lw_down_surf", "lw_up_surf"},
        {"radiation__sw_diffuse_surf", "sw_down_surf", "sw_direct_surf"},
        {"radiation__sw_net_surf_rts", "sw_down_surf_rts", "sw_up_surf_rts"},
        {"radiation__lw_net_surf_rts", "lw_down_surf_rts", "lw_up_surf_rts"},
        {"radiation__sw_diffuse_surf_rts", "sw_down_surf_rts", "sw_direct_surf_rts"}};
    for (const auto& d : differences) {
      if (!diagnostic_requested(d.id)) continue;
      Fld f = store[d.x];
      const Fld& y = store[d.y];
      for (std::size_t i = 0; i < f.r.size(); ++i) f.r[i] = f.r[i] - y.r[i];
      write_diagnostic(d.id, f, store);
    }
    for (const auto& [id, rate] : {std::pair{"radiation__sw_temperature_incr", "sw_heating_rate"}, std::pair{"radiation__lw_temperature_incr", "lw_heating_rate"}}) {
      if (!diagnostic_requested(id)) continue;
      Fld f = store[rate];
      for (double& x : f.r) x = model_.settings.dt * x;
      write_diagnostic(id, f, store);
    }
    if (diagnostic_requested("radiation__sw_direct_orog_incr_rts")) {
      Fld f = store["sw_direct_surf_rts"];
      const Fld &direct = store["sw_direct_surf_rts"], &correction = store["orographic_correction_rts"];
      for (int c = 0; c < store.nowned; ++c) {
        const std::size_t i = base(f, c);
        f.r[i] = direct.r[i] / correction.r[i];
        f.r[i] = -1.0 * f.r[i] + direct.r[i];
      }
      write_diagnostic("radiation__sw_direct_orog_incr_rts", f, store);
    }
  } else if (site == "derived") {
    column_totals();
    const PhysicsFields& p = *model_.physics;
    if (diagnostic_requested("w_in_w3")) model_.output->write("w_in_w3", p.w_in_w3);
    if (diagnostic_requested("processed__wbig")) {
      Fld f = store["theta"];
      atm::import_field(f, p.w_in_wth, store.ncells);
      for (double& x : f.r) x = x > 1.0 ? 1.0 : 0.0;
      write_diagnostic("processed__wbig", f, store);
    }
  }
}

// column_total_diagnostics_alg, but for the energies: the column integrals of the dry density and of each species' density, their sum, and the
// energy correction's rate
void AtmPhysics::column_totals() {
  static const char* const species[nummr] = {"m_v", "m_cl", "m_r", "m_s", "m_g", "m_ci"};
  Model& m = model_;
  const Settings& s = m.settings;
  const bool wet = diagnostic_requested("processed__tot_col_wetplusdry_mass"), encorr = diagnostic_requested("processed__tot_col_encorr"),
             dry = diagnostic_requested("processed__tot_col_dry_air_mass");
  const auto w3 = m.fs(lfric::FsKind::W3), twod = m.spaces.get_fs(m.meshes.twod, 0, 0, lfric::FsKind::W3);
  const auto integral = [&](const lfric::Field& f, const char* name) {
    lfric::Field total(twod, name);
    lfric::builtins::setval_c(total, 0.0);
    lfric::psy::invoke(encorr::compute_column_integral_kernel{}, f, m.height_w3, m.height_wth, total, s.planet_radius);
    return total;
  };
  lfric::Field dry_mass, wet_mass;
  if (dry || encorr || wet) dry_mass = integral(m.rho, "tot_col_dry_air_mass");
  if (dry) m.output->write("processed__tot_col_dry_air_mass", dry_mass);
  if (encorr) {
    const lfric::Field f(twod, "tot_col_encorr");
    // (without the energy correction the io_value's rate is zero)
    const double cv_t_dot = (s.cp - s.rd) * (m.encorr ? m.encorr->temperature_correction_rate : 0.0);
    lfric::builtins::a_times_X(f, cv_t_dot, dry_mass);
    m.output->write("processed__tot_col_encorr", f);
  }
  if (wet) {
    wet_mass = lfric::Field(twod, "tot_col_wetplusdry_mass");
    lfric::builtins::setval_X(wet_mass, dry_mass);
  }
  for (int i = 0; i < nummr; ++i) {
    const std::string id = std::string("processed__tot_col_") + species[i];
    const bool wanted = diagnostic_requested(id);
    if (!wanted && !wet) continue;
    const lfric::Field mr_w3(w3, "mr_w3"), rho_moist(w3, "rho_moist_X");
    if (s.physics.sample_physics_scalars)  // (map_physics_scalars)
      lfric::psy::invoke(smag::sample_wtheta_to_w3_kernel{}, mr_w3, m.mr[i]);
    else
      galerkin_project_scalar(m, mr_w3, m.mr[i]);
    lfric::builtins::X_times_Y(rho_moist, m.rho, mr_w3);
    const lfric::Field total = integral(rho_moist, "tot_col_moist_mass");
    if (wanted) m.output->write(id, total);
    if (wet) lfric::builtins::inc_X_plus_Y(wet_mass, total);
  }
  if (wet) m.output->write("processed__tot_col_wetplusdry_mass", wet_mass);
}

}  // namespace gungho_model
