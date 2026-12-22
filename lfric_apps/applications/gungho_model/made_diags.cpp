// The diagnostics the Fortran makes, where it sends its plain fields, from fields it has: averages over the surface tiles
// (sci_weighted_ave_kernel in jules_imp_diags_mod, jules_soil_diags_mod, jules_snow_diags_mod, jules_seaice_diags_mod), net and diffuse
// radiative fluxes (radiation_diags_mod), and column totals and strong ascent (diagnostic_alg_mod). Each is made only when a file takes it at this
// step (init_diag).
#include <map>
#include <string>
#include <utility>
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
#include "interfaces/physics_schemes_interface/kernel/cld_diags.hpp"
#include "interfaces/physics_schemes_interface/kernel/column_diags.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"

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

void AtmPhysics::optional_diagnostic(const std::string& id, const std::string& name, const std::string& like, const bool needed) {
  const bool taken = sampled(id);
  const bool wanted = writes_diagnostics_ && model_.output && (needed || taken);
  if (!wanted && store.has(name) && store[name].empty) return;
  const bool space = like == "2d" || like == "w3" || like == "wtheta";
  const Fld* const shape = space ? nullptr : &store[like];
  Fld f;
  f.name = name;
  f.fs = space ? store.get_space(like == "wtheta" ? lfric::FsKind::Wtheta : lfric::FsKind::W3, like == "2d") : shape->fs;
  f.ndf = f.fs->ndf();
  f.nlay = f.fs->nlayers();
  if (shape) f.ndata = shape->ndata;
  f.empty = !wanted;
  f.r.assign(wanted ? static_cast<std::size_t>(f.fs->undf()) * static_cast<std::size_t>(f.ndata) : 1, 0.0);
  store.add(std::move(f));
}

// initialise_diags_for_conv and initialise_diags_for_comorph, but for cv_base and cv_top, which the kernels always make
void AtmPhysics::convection_diagnostics(const bool comorph) {
  const auto id = [](const std::string& n) { return "convection__" + n; };
  // some are made from others
  const std::map<std::string, bool> needed = {
      {"pres_cv_base", sampled(id("conv_cloud_base_icao_height"))},
      {"pres_cv_top", sampled(id("conv_cloud_top_icao_height"))},
      {"pres_lowest_cv_base", sampled(id("lowest_conv_cloud_base_icao_height"))},
      {"pres_lowest_cv_top", sampled(id("lowest_conv_cloud_top_icao_height"))},
      {"massflux_up_half", sampled(id("massflux_up_cmpta"))},
      {"shallow_in_col", sampled(id("massflux_up_cmpta")) || sampled(id("dth_conv_noshal")) || sampled(id("dmv_conv_noshal"))}};
  const auto make = [&](const char* like, const std::vector<std::string>& names) {
    for (const std::string& n : names) optional_diagnostic(id(n), n, like, needed.count(n) && needed.at(n));
  };
  make("2d", {"lowest_cv_base", "lowest_cv_top", "pres_cv_base", "pres_cv_top", "pres_lowest_cv_base", "pres_lowest_cv_top", "lowest_cca_2d"});
  make("wtheta", {"entrain_up", "entrain_down", "detrain_up", "detrain_down"});
  make("w3", {"massflux_up_half"});
  if (comorph) return;
  make("2d", {"deep_in_col", "shallow_in_col", "mid_in_col", "freeze_level", "deep_prec", "shallow_prec", "mid_prec", "deep_term", "cape_timescale", "deep_cfl_limited", "mid_cfl_limited"});
  make("wtheta", {"dd_dt", "dd_dq", "deep_dt", "deep_dq", "deep_massflux", "shallow_dt",
                 "shallow_dq", "shallow_massflux", "mid_dt", "mid_dq", "mid_massflux", "deep_tops", "cca_unadjusted", "ccw_unadjusted",
                 "dth_conv_noshal", "dmv_conv_noshal"});
  make("w3", {"massflux_up_cmpta"});
}

// A zero field of one value a dof: "2d" (a value a column), "w3" or "wtheta". (Not a copy of one of the store's: which it has depends on the run's schemes.)
Fld AtmPhysics::blank(const std::string& shape) const {
  Fld f;
  f.name = "made";
  f.fs = store.get_space(shape == "wtheta" ? lfric::FsKind::Wtheta : lfric::FsKind::W3, shape == "2d");
  f.ndf = f.fs->ndf();
  f.nlay = f.fs->nlayers();
  f.r.assign(static_cast<std::size_t>(f.fs->undf()), 0.0);
  return f;
}

// The made diagnostics of a site of diagnostic_table.inc: those with an empty field name there
void AtmPhysics::write_made_fields(const std::string& site) {
  const auto twod = [&]() { return blank("2d"); };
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
  } else if (site == "cloud") {
    cloud_amounts();
  } else if (site == "conv_gr" || site == "conv_comorph") {
    if (site == "conv_comorph") {
      // output_diags_for_comorph shares the large-scale rain and snow with the convection
      const Fld& fraction = store["conv_ppn_frac"];
      const struct { const char *id, *flux; bool convective; } shares[] = {{"convection__conv_rain", "ls_rain", true},
                                                                          {"convection__conv_snow", "ls_snow", true},
                                                                          {"microphysics__ls_rain", "ls_rain", false},
                                                                          {"microphysics__ls_snow", "ls_snow", false}};
      for (const auto& [id, flux, convective] : shares) {
        if (!diagnostic_requested(id)) continue;
        Fld f = store[flux];
        for (std::size_t i = 0; i < f.r.size(); ++i) f.r[i] = (convective ? fraction.r[i] : 1.0 - fraction.r[i]) * f.r[i];
        write_diagnostic(id, f, store);
      }
    }
    // icao_heights_kernel
    const double g_over_r = lfric::physics::planet_constants_mod::g / lfric::physics::planet_constants_mod::r;
    const std::pair<const char*, const char*> heights[] = {{"convection__conv_cloud_base_icao_height", "pres_cv_base"},
                                                           {"convection__conv_cloud_top_icao_height", "pres_cv_top"},
                                                           {"convection__lowest_conv_cloud_base_icao_height", "pres_lowest_cv_base"},
                                                           {"convection__lowest_conv_cloud_top_icao_height", "pres_lowest_cv_top"}};
    for (const auto& [id, pressure] : heights) {
      if (!diagnostic_requested(id)) continue;
      Fld f = store[pressure];
      for (double& x : f.r) x = lfric::physics::icao_height(x, g_over_r);
      write_diagnostic(id, f, store);
    }
  } else if (site == "bl_imp") {
    // output_diags_for_bl_imp: the wind stress on every level (mapped to the cells for the friction velocity), and what is mapped at the surface
    if (diagnostic_requested("turbulence__taux")) model_.output->write("turbulence__taux", port_tmp_.at("taux_diag"));
    if (diagnostic_requested("turbulence__tauy")) model_.output->write("turbulence__tauy", port_tmp_.at("tauy_diag"));
    const auto surface = [&](const char* w2_field, const char* id_u, const char* id_v, const char* id_speed) {
      if (!diagnostic_requested(id_u) && !diagnostic_requested(id_v) && !(id_speed && diagnostic_requested(id_speed))) return;
      const auto [pu, pv] = winds_of_the_surface(w2_field);
      const auto du = pu.data(), dv = pv.data();
      Fld u = twod(), v = twod(), speed = twod();
      for (int c = 0; c < store.nowned; ++c) {
        const std::size_t i = base(u, c);
        u.r[i] = du(pu.fs().dofmap_host(c, 0));
        v.r[i] = dv(pv.fs().dofmap_host(c, 0));
        const double u2 = u.r[i] * u.r[i], v2 = v.r[i] * v.r[i];
        speed.r[i] = std::pow(u2 + v2, 0.5);
      }
      write_diagnostic(id_u, u, store);
      write_diagnostic(id_v, v, store);
      if (id_speed) write_diagnostic(id_speed, speed, store);
    };
    surface("tau_ssi_w2", "surface__taux_ssi", "surface__tauy_ssi", nullptr);
    surface("wind10m_neut_w2", "surface__u10m_neut", "surface__v10m_neut", "surface__wspd10m_neut");
    surface("pseudotau_w2", "surface__pseudotaux", "surface__pseudotauy", nullptr);
  } else if (site == "derived") {
    column_diagnostics();
    mean_sea_level_pressure();
    pressure_level_diagnostics();
    vorticity_and_divergence_diagnostics();
    column_totals();
    const PhysicsFields& p = *model_.physics;
    if (diagnostic_requested("w_in_w3")) model_.output->write("w_in_w3", p.w_in_w3);
    if (diagnostic_requested("processed__wbig")) {
      Fld f = blank("wtheta");
      atm::import_field(f, p.w_in_wth, store.ncells);
      for (double& x : f.r) x = x > 1.0 ? 1.0 : 0.0;
      write_diagnostic("processed__wbig", f, store);
    }
  }
}

// rh_diag_alg's relative humidity [%] on the model levels, with respect to water, or to ice below freezing
Fld AtmPhysics::relative_humidity(const bool water_only) {
  namespace pc = lfric::physics::planet_constants_mod;
  Fld theta = blank("wtheta"), rh = blank("wtheta");
  atm::import_field(theta, model_.theta, store.ncells);
  atm::import_field(rh, model_.mr[imr_v], store.ncells);
  const Fld& exner = store["exner_in_wth"];
  for (int c = 0; c < store.nowned; ++c)
    for (int k = 0; k <= store.nlayers; ++k) {
      const std::size_t i = base(theta, c) + static_cast<std::size_t>(k);
      const double pressure = pc::p_zero * std::pow(exner.r[i], pc::recip_kappa), temperature = theta.r[i] * exner.r[i];
      double msat;
      if (water_only)
        lfric::physics::qsat_wat_mix(&msat, &temperature, &pressure, 1);
      else
        lfric::physics::qsat_mix(&msat, &temperature, &pressure, 1);
      rh.r[i] = 100.0 * (rh.r[i] / msat);
    }
  return rh;
}

// rh_diag_alg (on the model levels), freeze_lev_alg, tropopause_diags_alg, zenith_delay_alg and height_lev_diags_alg, on the fields of the end of the step
void AtmPhysics::column_diagnostics() {
  namespace ph = lfric::physics;
  namespace pc = lfric::physics::planet_constants_mod;
  const Settings& s = model_.settings;
  const int nl = store.nlayers;
  const auto wanted = [&](const char* id) { return diagnostic_requested(id); };
  const bool rh_ice = wanted("processed__rh_ice"), rh_water = wanted("processed__rh_water"), freeze = wanted("processed__freeze_lev"),
             zenith = wanted("processed__zenith_total_delay"), u50m = wanted("processed__u50m"), v50m = wanted("processed__v50m");
  const char* const trop_ids[] = {"aviation__trop_height", "aviation__trop_temperature", "aviation__trop_pressure", "aviation__trop_icao_height"};
  bool trop = false;
  for (const char* id : trop_ids) trop = trop || wanted(id);
  if (!(rh_ice || rh_water || freeze || zenith || u50m || v50m || trop)) return;

  pc::init(nml_);
  // the prognostic fields, not the store's copies, which the physics changes in the step
  Fld theta = blank("wtheta"), mv = blank("wtheta"), total_mass = blank("wtheta"), exner_w3 = blank("w3");
  atm::import_field(theta, model_.theta, store.ncells);
  atm::import_field(mv, model_.mr[imr_v], store.ncells);
  atm::import_field(total_mass, model_.moist_dyn[gungho_model::total_mass], store.ncells);
  atm::import_field(exner_w3, model_.exner, store.ncells);
  const Fld &exner = store["exner_in_wth"], &u = store["u_in_w3"], &v = store["v_in_w3"];
  const auto z_wth = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), model_.height_wth.data());
  const auto z_w3 = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), model_.height_w3.data());
  const double g_over_r = pc::g / pc::r;

  if (rh_water) write_diagnostic("processed__rh_water", relative_humidity(true), store);
  if (rh_ice) write_diagnostic("processed__rh_ice", relative_humidity(false), store);

  const auto twod = [&]() { return blank("2d"); };
  Fld freeze_lev = twod(), delay = twod(), trop_out[4] = {twod(), twod(), twod(), twod()}, wind[2] = {twod(), twod()};
  std::vector<double> height_agl(static_cast<std::size_t>(nl));
  for (int c = 0; c < store.nowned; ++c) {
    const std::size_t w = base(theta, c), h = base(exner_w3, c), i = base(freeze_lev, c);
    const double *t0 = &theta.r[w], *e0 = &exner.r[w], *zt = &z_wth(w), *zr = &z_w3(h);
    if (freeze) ph::freeze_level(nl, t0, &mv.r[w], &total_mass.r[w], e0, zt, pc::p_zero, pc::kappa, freeze_lev.r[i]);
    if (zenith)
      delay.r[i] = ph::zenith_delay(nl, &exner_w3.r[h], e0, &mv.r[w], &total_mass.r[w], zr, zt, s.p_zero, s.cp / s.rd, s.rd, pc::g, pc::grcp,
                                    pc::c_virtual, pc::repsilon);
    if (trop) {
      const ph::Tropopause t = ph::tropopause_diags(nl, t0, e0, zt, s.p_zero, s.kappa, g_over_r);
      trop_out[0].r[i] = t.height;
      trop_out[1].r[i] = t.temperature;
      trop_out[2].r[i] = t.pressure;
      trop_out[3].r[i] = ph::icao_height(t.pressure, g_over_r);
    }
    if (u50m || v50m) {
      for (int k = 0; k < nl; ++k) height_agl[static_cast<std::size_t>(k)] = zr[k] - zt[0];  // (height_above_surface_kernel)
      wind[0].r[i] = ph::level_interp_linear(nl, &u.r[h], height_agl.data(), 50.0);
      wind[1].r[i] = ph::level_interp_linear(nl, &v.r[h], height_agl.data(), 50.0);
    }
  }
  write_diagnostic("processed__freeze_lev", freeze_lev, store);
  write_diagnostic("processed__zenith_total_delay", delay, store);
  for (int j = 0; j < 4; ++j) write_diagnostic(trop_ids[j], trop_out[j], store);
  write_diagnostic("processed__u50m", wind[0], store);
  write_diagnostic("processed__v50m", wind[1], store);
}

// output_diags_for_cld's cloud amounts, bases and tops, from the large-scale and convective cloud together. (Not its icing indices.)
void AtmPhysics::cloud_amounts() {
  using lfric::physics::CldDiags;
  static const struct { const char* id; double* CldDiags::*out; } diags[] = {
      {"cloud__cloud_amount_max", &CldDiags::cld_amount_max},
      {"cloud__cloud_amount_rnd", &CldDiags::cld_amount_rnd},
      {"cloud__cloud_amount_maxrnd", &CldDiags::cld_amount_maxrnd},
      {"cloud__ceilometer_cloud_amount_maxrnd", &CldDiags::ceil_cld_amount_maxrnd},
      {"cloud__cloud_base_0p1_okta", &CldDiags::cld_base_0p1_okta},
      {"cloud__cloud_base_2p5_okta", &CldDiags::cld_base_2p5_okta},
      {"cloud__cloud_base_4p5_okta", &CldDiags::cld_base_4p5_okta},
      {"cloud__cloud_base_7p9_okta", &CldDiags::cld_base_7p9_okta},
      {"cloud__cloud_top_2p5_okta", &CldDiags::cld_top_2p5_okta},
      {"cloud__low_cloud_base_altitude", &CldDiags::low_cld_base_altitude},
      {"cloud__very_low_type_cloud_amount", &CldDiags::very_low_cld_amount},
      {"cloud__low_type_cloud_amount", &CldDiags::low_cld_amount},
      {"cloud__medium_type_cloud_amount", &CldDiags::medium_cld_amount},
      {"cloud__high_type_cloud_amount", &CldDiags::high_cld_amount},
      {"cloud__very_high_type_cloud_amount", &CldDiags::very_high_cld_amount},
      {"cloud__cloud_fraction_below_1000feet_asl", &CldDiags::cloud_fraction_below_1000feet_asl}};
  constexpr std::size_t n = sizeof diags / sizeof diags[0];
  std::vector<Fld> made(n);
  bool any = false;
  for (std::size_t i = 0; i < n; ++i) {
    if (!diagnostic_requested(diags[i].id)) continue;
    made[i] = blank("2d");
    any = true;
  }
  const bool combined_wanted = diagnostic_requested("cloud__combined_cloud_amount");
  if (!any && !combined_wanted) return;
  const Fld &cca = store["cca"], &area = store["area_fraction"];
  Fld combined = area;
  for (std::size_t i = 0; i < combined.r.size(); ++i) {
    const double ls_fraction = (1.0 - cca.r[i]) * area.r[i];
    combined.r[i] = ls_fraction + cca.r[i];
  }
  if (combined_wanted) write_diagnostic("cloud__combined_cloud_amount", combined, store);
  if (!any) return;
  Fld mr_ice = store["mr(imr_s)"];
  if (nml_.get_logical("microphysics", "microphysics_casim", false)) atm::inc_X_plus_Y(mr_ice, store["mr(imr_ci)"]);
  const Fld &frozen = store["frozen_fraction"], &rho = store["rho_in_wth"];
  const auto z_wth = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), model_.height_wth.data());
  const auto z_w3 = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), model_.height_w3.data());
  const lfric::FunctionSpace &wth = model_.height_wth.fs(), &w3 = model_.height_w3.fs();
  const bool filter = nml_.get_logical("cloud", "filter_optical_depth", false);
  const double thresh = filter ? nml_.get_real("cloud", "opt_depth_thresh") : 0.0;
  for (int c = 0; c < store.nowned; ++c) {
    const int w = wth.dofmap_host(c, 0), h = w3.dofmap_host(c, 0);
    CldDiags out;
    for (std::size_t i = 0; i < n; ++i)
      if (!made[i].r.empty()) out.*(diags[i].out) = &made[i].r[base(made[i], c)];
    const std::size_t above = static_cast<std::size_t>(h) + static_cast<std::size_t>(store.nlayers);
    lfric::physics::cld_diags_code(store.nlayers, &combined.r[w], out, &mr_ice.r[w], &frozen.r[w], &z_wth(w), &rho.r[w], &z_w3(h),
                                   above < z_w3.extent(0) ? z_w3(above) : 0.0, thresh, filter);
  }
  for (std::size_t i = 0; i < n; ++i)
    if (!made[i].r.empty()) write_diagnostic(diags[i].id, made[i], store);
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
