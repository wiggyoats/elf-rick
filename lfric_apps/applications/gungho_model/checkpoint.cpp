// Checkpoint and restart (see checkpoint.hpp).
#include "applications/gungho_model/checkpoint.hpp"

#include <map>
#include <Kokkos_Core.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

#include "applications/gungho_model/atm_fields.hpp"
#include "applications/gungho_model/atm_physics.hpp"
#include "applications/gungho_model/chemistry_fields.hpp"
#include "applications/gungho_model/energy_correction.hpp"
#include "applications/gungho_model/tracer_transport.hpp"
#include "applications/gungho_model/ffsl.hpp"
#include "applications/gungho_model/gungho_model.hpp"
#include "applications/gungho_model/lam.hpp"
#include "applications/gungho_model/split_combine_w2_field_kernels.hpp"
#include "infrastructure/invoke.hpp"
#include "infrastructure/log.hpp"
#include "infrastructure/namelist.hpp"
#include "components/science/builtins.hpp"

namespace gungho_model {

using namespace lfric;

namespace {

[[noreturn]] void not_ported(const std::string& what) {
  throw std::runtime_error("checkpoint: " + what + " is not ported");
}

// The settings of the namelist the list of fields depends on.
struct Cfg {
  NamelistFile nml;
  explicit Cfg(const std::string& path) : nml(path) {}
  std::string s(const char* g, const char* k, const char* d) const { return nml.get_string(g, k, d); }
  bool b(const char* g, const char* k, bool d = false) const { return nml.get_logical(g, k, d); }
  int i(const char* g, const char* k, int d) const { return nml.raw(g, k) ? nml.get_int(g, k) : d; }
};

}  // namespace

bool starts_from_checkpoint(const Model& model) { return model.config.io.checkpoint_read || model.settings.checkpoint_dump.on; }

std::vector<int> checkpoint_steps(const Model& model) {
  const Config::Io& io = model.config.io;
  const double dt = model.settings.dt;
  std::vector<int> steps;
  for (const double t : io.checkpoint_times) steps.push_back(static_cast<int>(std::lround(t / dt)));
  const int last = model.config.time.timestep_end;
  if (io.end_of_run_checkpoint) {
    bool present = false;
    for (const double t : io.checkpoint_times) present = present || std::abs(t - last * dt) <= 1.0e-10 * std::max(1.0, last * dt);
    if (!present) steps.push_back(last);
  }
  return steps;
}

std::string checkpoint_path(const Model& model, const int step) {
  char suffix[32];
  std::snprintf(suffix, sizeof suffix, "_%010d", step);
  return model.config.io.checkpoint_stem_name + suffix;
}

std::string checkpoint_id(const Model& model, const int step) {
  const std::string p = checkpoint_path(model, step);
  const std::size_t slash = p.rfind('/');
  return slash == std::string::npos ? p : p.substr(slash + 1);
}

namespace {

// The values the persistor adds that are not fields (io_values, written as a (1, n) array on an axis).
bool is_persistor_value(const std::string& name) {
  return name == "random_seed" || name.rfind("spt_", 0) == 0 || name.rfind("skeb_", 0) == 0;
}

// Whether theta_ref, rho_ref, exner_ref and the moist_dyn_*_ref are checkpoint fields (process_gungho_prognostics).
bool reference_flag(const Model& model) {
  const Config& c = model.config;
  const int freq = static_cast<int>(std::lround(model.settings.si.reference_reset_time / model.settings.dt));
  const int first = c.time.timestep_start, last = c.time.timestep_end;
  bool flag = (first - 1) % freq != 0 || last % freq != 0;
  if (starts_from_checkpoint(model) && (first - 1) % freq == 0 && last % freq != 0) flag = false;
  return flag;
}

// The flag of a radiation-type field that is only calculated every n steps (the "_rts" fields, radaer, cosp): the run's
// first step starts, or its last ends, off a calculation step.
bool cadence_flag(const Model& model, const int n) {
  const Config& c = model.config;
  const int first = c.time.timestep_start, last = c.time.timestep_end;
  bool flag = (first - 1) % n != 0 || last % n != 0;
  if (starts_from_checkpoint(model) && (first - 1) % n == 0 && last % n != 0) flag = false;
  return flag;
}

}  // namespace

// gungho_model_mod's `legacy`: on a planar, periodic mesh the dynamics' prognostics are checkpointed on the legacy domains, and the wind whole.
bool legacy_checkpoint(const Model& model) {
  const Cfg cfg(model.config_path);
  return cfg.s("base_mesh", "geometry", "spherical") == "planar" && cfg.s("base_mesh", "topology", "fully_periodic") == "fully_periodic";
}

std::map<std::string, std::string> legacy_checkpoint_domains(const Model& model) {
  if (!legacy_checkpoint(model)) return {};
  std::map<std::string, std::string> m = {{"u", "legacy_W2"}, {"rho", "legacy_W3"}, {"exner", "legacy_W3"}, {"ageofair", "legacy_W3"}};
  for (const char* n : {"theta", "m_v", "m_cl", "m_r", "m_ci", "m_s", "m_g"}) m[n] = "legacy_Wtheta";
  return m;
}

std::vector<std::string> checkpoint_field_names(const Model& model) {
  const Settings& st = model.settings;
  const Cfg cfg(model.config_path);
  const auto sec = [&](const char* k) { return cfg.s("section_choice", k, "none"); };
  std::vector<std::string> n;
  const auto add = [&](std::initializer_list<const char*> names) {
    for (const char* x : names) n.push_back(x);
  };
  const auto add_s = [&](const std::string& x) { n.push_back(x); };

  // ---- process_gungho_prognostics ----
  const bool refs = reference_flag(model);
  const bool legacy = legacy_checkpoint(model);
  if (legacy) add({"theta", "u", "rho", "exner"});
  else add({"theta", "h_u", "v_u", "rho", "exner"});
  if (refs) add({"theta_ref", "rho_ref", "exner_ref"});
  add({"m_v", "m_cl", "m_r", "m_s", "m_g", "m_ci"});
  if (refs) add({"moist_dyn_gas_law_ref", "moist_dyn_total_mass_ref", "moist_dyn_water_ref"});
  if (st.transport.transport_ageofair) add({"ageofair"});

  // ---- the persistor's values (gungho_model_mod) ----
  if (cfg.s("energy_correction", "encorr_usage", "none") != "none") add({"temperature_correction_rate"});
  if (sec("stochastic_physics") == "um") {
    // (the random parameters have no state of their own in the checkpoint: a restart makes them again, from a seed of its start date)
    const bool rp = cfg.b("stochastic_physics", "use_random_parameters");
    const bool spt = cfg.b("stochastic_physics", "use_spt"), skeb = cfg.b("stochastic_physics", "use_skeb");
    if (!spt && !skeb && !rp && cfg.s("stochastic_physics", "blpert_type", "off") == "off") not_ported("the random seed of a run with neither SPT, SKEB, blpert nor random parameters");
    add({"random_seed"});
    if (spt) add({"spt_spectral_coeffc", "spt_spectral_coeffs", "spt_power_law"});
    if (skeb) add({"skeb_spectral_coeffc", "skeb_spectral_coeffs", "skeb_power_law"});
  }
  if (cfg.b("esm_couple", "l_esm_couple")) not_ported("the coupling fields");
  // the lateral boundary fields (create_lbcs_mod process_lbc_fields: checkpointed with analytic LBCs only; those read from a file
  // are re-read at the restart date)
  if (st.lam.on) {
    if (legacy) not_ported("the limited-area fields of a periodic mesh");
    const std::string lbc = cfg.s("initialization", "lbc_option", "none");
    if (lbc == "analytic") {
      add({"lbc_theta", "lbc_h_u", "lbc_v_u", "lbc_rho", "lbc_exner", "boundary_h_u_diff", "boundary_v_u_diff", "boundary_h_u_driving",
           "boundary_v_u_driving"});
      if (st.moisture_formulation != "dry") add({"lbc_m_v", "lbc_m_cl", "lbc_m_r", "lbc_m_s", "lbc_m_g", "lbc_m_ci"});
    } else if (lbc != "um2lfric_file") {
      not_ported("the limited-area fields of lbc_option " + lbc);
    }
  }

  if (!st.use_physics || !st.physics.um_physics) return n;

  // ---- process_physics_prognostics ----
  const bool jules = sec("surface") == "jules", socrates = sec("radiation") == "socrates";
  const bool bl_um = sec("boundary_layer") == "um", conv_um = sec("convection") == "um", cloud_um = sec("cloud") == "um";
  const bool orog_um = sec("orographic_drag") == "um";
  const bool any_phys = sec("surface") != "none" || sec("radiation") != "none" || sec("orographic_drag") != "none" ||
                        sec("stochastic_physics") != "none" || sec("boundary_layer") != "none";
  if (!any_phys) return n;
  if (cfg.b("jules_surface", "l_urban2t")) not_ported("the two-tile urban fields");
  const std::string chem = cfg.s("chemistry", "chem_scheme", "none");
  const bool glomap_um = sec("aerosol") == "um";
  const std::string glomap = cfg.s("aerosol", "glomap_mode", "climatology");
  const bool strat = chem == "strattrop" || chem == "strat_test";
  const bool ukca = glomap_um && glomap == "ukca";
  // offline oxidants are checkpointed (with empty fields otherwise) when GLOMAP-mode runs with UKCA; with another aerosol scheme the
  // Fortran's empty h2o2_limit would be a field to check
  if (chem == "offline_ox" && !ukca) not_ported("offline oxidants without glomap_mode 'ukca'");
  // a gas the radiation reads from the chemistry fields is checkpointed, once (StratTrop and GLOMAP-mode UKCA have some of them anyway)
  const auto active_gas = [&](const char* g) {
    const std::string opt = cfg.s("radiative_gases", (std::string(g) + "_rad_opt").c_str(), "off");
    if (std::string(g) == "h2o") return opt == "ancil" || (opt == "prognostic" && st.moisture_formulation == "dry");
    return opt == "ancil" || opt == "prognostic";
  };
  if (cfg.s("radiative_gases", "o3_rad_opt", "off") == "prognostic") not_ported("the radiatively active gas o3");

  const bool albedo_obs = cfg.b("jules_radiation", "l_albedo_obs");
  if (jules && albedo_obs) add({"albedo_obs_vis", "albedo_obs_nir"});
  add({"ozone"});
  const std::string topography = cfg.s("radiation", "topography", "flat");
  if (socrates && topography != "flat") add({"slope_angle", "slope_aspect", "skyview"});
  if (socrates && topography == "horizon") add({"horizon_angle", "horizon_aspect"});
  if (socrates && cadence_flag(model, cfg.i("radiation", "n_radstep", 1)))
    add({"lw_down_surf_rts", "sw_down_surf_rts", "sw_direct_surf_rts", "sw_down_blue_surf_rts", "sw_direct_blue_surf_rts",
         "lw_up_surf_rts", "sw_up_surf_rts", "lw_up_toa_rts", "sw_up_toa_rts", "sw_direct_toa_rts", "cos_zenith_angle_rts",
         "lit_fraction_rts", "stellar_irradiance_rts", "sin_stellar_declination_rts", "stellar_eqn_of_time_rts",
         "orographic_correction_rts", "sw_heating_rate_rts", "lw_heating_rate_rts", "lw_up_tile_rts", "sw_up_tile_rts",
         "sw_up_blue_tile_rts"});
  if (socrates && cadence_flag(model, cfg.i("radiation", "n_radstep", 1)) && cfg.b("radiation", "l_inc_radstep"))
    add({"lw_down_surf_rtsi", "sw_down_surf_rtsi", "sw_direct_surf_rtsi", "sw_down_blue_surf_rtsi", "sw_direct_blue_surf_rtsi",
         "lw_up_surf_rtsi", "sw_up_surf_rtsi", "lw_up_toa_rtsi", "sw_up_toa_rtsi", "sw_direct_toa_rtsi", "sw_heating_rate_rtsi",
         "lw_heating_rate_rtsi", "lw_up_tile_rtsi", "sw_up_tile_rtsi", "sw_up_blue_tile_rtsi"});
  // the superstepped RADAER's band-resolved optical properties (checkpointed unless both ends of the run are radaer steps)
  if (cfg.b("aerosol", "l_radaer") && cadence_flag(model, cfg.i("aerosol", "n_radaer_step", 1) * cfg.i("radiation", "n_radstep", 1)))
    add({"aer_mix_ratio", "aer_sw_absorption", "aer_sw_scattering", "aer_sw_asymmetry", "aer_lw_absorption", "aer_lw_scattering",
         "aer_lw_asymmetry"});
  // the COSP diagnostics' lit fraction (checkpointed unless both ends of the run are COSP steps: never with n_cosp_step 1)
  if (cfg.b("cosp", "l_cosp") && cadence_flag(model, cfg.i("cosp", "n_cosp_step", 1))) add({"lit_fraction_cosp"});
  if (cfg.b("microphysics", "l_mcr_precfrac")) add({"precfrac"});
  if (cfg.b("microphysics", "microphysics_casim")) add({"nl_mphys", "nr_mphys", "ni_mphys", "ns_mphys", "ng_mphys"});
  if (sec("electric") == "um") add({"flash_potential"});
  if (bl_um || jules || orog_um) add({"sd_orog", "grad_xx_orog", "grad_xy_orog", "grad_yy_orog", "peak_to_trough_orog", "silhouette_area_orog"});
  if (bl_um) add({"zh"});
  if (cfg.b("microphysics", "turb_gen_mixph")) add({"wvar"});
  if (bl_um && cfg.s("blayer", "bl_scheme", "Kprof") == "HoC") {
    add({"tke_bl"});
    if (cfg.b("blayer", "shcu_buoy")) add({"zhpar_shcu"});
    if (cfg.s("blayer", "bdy_tke", "") != "deardorff") add({"tsq_bl", "qsq_bl", "cov_bl"});
  }
  const std::string cv = cfg.s("convection", "cv_scheme", "gregory_rowntree");
  if (conv_um && cfg.b("spectral_gwd", "add_cgw")) add({"conv_rain", "conv_snow"});
  if (conv_um && cfg.b("jules_surface", "srf_ex_cnv_gust")) add({"dd_mf_cb"});
  if (conv_um) {
    const std::string rep = cfg.s("radiation", "cloud_representation", "combined");
    if (rep == "combined" || rep == "conv_strat_liq_ice" || rep == "split") add({"cca", "ccw"});
  }
  if (cfg.b("convection", "l_conv_prog_dtheta")) add({"conv_prog_dtheta"});
  if (cfg.b("convection", "l_conv_prog_dq")) add({"conv_prog_dmv"});
  if (conv_um && cv == "gregory_rowntree") add({"conv_prog_precip"});
  if (cloud_um) {
    if (socrates) add({"area_fraction"});
    add({"liquid_fraction", "frozen_fraction", "bulk_fraction"});
  }
  if (jules) {
    add({"z0msea", "surface_conductance"});
    if (cfg.b("jules_radiation", "l_sea_alb_var_chl")) add({"chloro_sea"});
    add({"tile_fraction", "tile_temperature", "screen_temperature", "time_since_transition", "canopy_water", "tile_lw_grey_albedo"});
    if (albedo_obs) add({"albedo_obs_scaling"});
    add({"leaf_area_index", "canopy_height", "sea_ice_thickness", "sea_ice_temperature"});
  }
  if (cfg.s("specified_surface", "surf_temp_forcing", "none") == "int_flux") add({"internal_flux"});
  if (jules) {
    // (sea_surf_temp_pert is a checkpoint field with iau_sst and the ocean coupling only, which stops above)
    add({"soil_albedo"});
    if (cfg.b("jules_surface", "l_vary_z0m_soil")) add({"soil_roughness"});
    add({"soil_thermal_cond", "mean_topog_index", "a_sat_frac", "c_sat_frac", "a_wet_frac", "c_wet_frac", "soil_sat_frac",
         "water_table", "wetness_under_soil", "soil_moist_wilt", "soil_moist_crit", "soil_moist_sat", "soil_cond_sat",
         "soil_thermal_cap", "soil_suction_sat", "clapp_horn_b", "soil_temperature", "soil_moisture", "unfrozen_soil_moisture",
         "frozen_soil_moisture", "tile_snow_mass", "tile_snow_rgrain", "n_snow_layers", "snow_depth", "snowpack_density",
         "snow_under_canopy", "snow_layer_thickness", "snow_layer_ice_mass", "snow_layer_liq_mass", "snow_layer_temp",
         "snow_layer_rgrain", "snow_soot"});
  }
  // the chemistry scheme's fields (offline oxidants and the aerosol precursors, checkpointed with GLOMAP-mode UKCA)
  // StratTrop: the 12 emissions (with GLOMAP-mode UKCA or dust_and_clim aerosol), then the tracers
  if (strat && glomap_um && (ukca || glomap == "dust_and_clim")) for (const std::string& e : strattrop_emission_list()) add_s(e);
  if (strat) for (const std::string& t : strattrop_checkpoint_tracers()) add_s(t);
  for (const char* g : {"ch4", "co", "n2o", "h2", "nh3"})
    if (!strat && active_gas(g)) add({g});
  for (const char* g : {"co2", "h2o", "hcn", "he", "n2", "o2", "cs", "k", "li", "na", "rb", "tio", "vo"})
    if (active_gas(g)) add({g});
  if (!ukca && active_gas("so2")) add({"so2"});
  if (ukca) add({"h2o2", "o3", "no3", "oh", "ho2", "dms", "so2", "h2so4", "dmso", "monoterpene", "secondary_organic"});
  if (ukca && chem == "offline_ox") add({"h2o2_limit"});
  // the aerosol scheme's 2D and 3D fields
  if (ukca) {
    // (emissions GC3: the high-level SO2 here and the 3D biomass burning before the natural SO2; GC5: the four biomass 2D fields)
    const bool gc3 = cfg.s("aerosol", "emissions", "GC3") == "GC3";
    add({"dms_conc_ocean", "emiss_bc_biofuel", "emiss_bc_fossil", "emiss_dms_land", "emiss_monoterp", "emiss_om_biofuel", "emiss_om_fossil",
         "emiss_so2_low"});
    if (gc3) {
      add({"emiss_so2_high", "surf_wetness", "emiss_bc_biomass", "emiss_om_biomass"});
    } else {
      add({"emiss_bc_biomass_high", "emiss_bc_biomass_low", "emiss_om_biomass_high", "emiss_om_biomass_low", "surf_wetness"});
    }
    add({"emiss_so2_nat"});
  }
  if (glomap_um && (ukca || glomap == "dust_and_clim")) add({"soil_clay", "soil_sand"});
  if (ukca) add({"n_nuc_sol", "nuc_sol_su", "nuc_sol_om"});
  // the GLOMAP-mode climatology and dust fields
  if (glomap_um && (glomap == "climatology" || glomap == "dust_and_clim" || ukca)) {
    add({"n_ait_sol", "ait_sol_su", "ait_sol_bc", "ait_sol_om", "n_acc_sol", "acc_sol_su", "acc_sol_bc", "acc_sol_om",
         "acc_sol_ss", "n_cor_sol", "cor_sol_su", "cor_sol_bc", "cor_sol_om", "cor_sol_ss", "n_ait_ins", "ait_ins_bc",
         "ait_ins_om", "n_acc_ins", "acc_ins_du", "n_cor_ins", "cor_ins_du"});
    if (ukca) {
      add({"cloud_drop_no_conc"});
      for (const char* k : {"drydp", "wetdp", "rhopar"})
        for (const char* m : {"ait_sol", "acc_sol", "cor_sol", "ait_ins", "acc_ins", "cor_ins"})
          if (std::string(k) != "wetdp" || std::string(m).find("_sol") != std::string::npos) add_s(std::string(k) + "_" + m);
      for (const char* x : {"wat_ait_sol", "wat_acc_sol", "wat_cor_sol", "su_ait_sol", "bc_ait_sol", "om_ait_sol", "su_acc_sol", "bc_acc_sol",
                            "om_acc_sol", "ss_acc_sol", "su_cor_sol", "bc_cor_sol", "om_cor_sol", "ss_cor_sol", "bc_ait_ins", "om_ait_ins",
                            "du_acc_ins", "du_cor_ins"})
        add_s(std::string("pvol_") + x);
    }
  }
  if (glomap_um && (ukca || glomap == "dust_and_clim")) add({"dust_mrel"});
  // the murk aerosol (a prognostic one is checkpointed; murk_source, the ancillary emission, is not)
  if (cfg.b("aerosol", "murk_prognostic")) add({"murk"});
  // EasyAerosol: the band-resolved climatologies (shortwave, then longwave)
  for (const char* sw_lw : {"sw", "lw"})
    if (cfg.b("aerosol", (std::string("easyaerosol_") + sw_lw).c_str()))
      for (const char* q : {"absorption", "extinction", "asymmetry"}) add_s(std::string("easy_") + q + "_" + sw_lw);
  // the stochastic physics' 2D fields (process_physics_prognostics, last): the boundary-layer perturbations' random field and flag
  if (sec("stochastic_physics") == "um" && cfg.s("stochastic_physics", "blpert_type", "off") != "off") add({"blpert_rand_fld", "blpert_flag"});
  return n;
}

void checkpoint_setup_output(const Model& model, io::XiosSetup& setup) {
  const Config::Io& io = model.config.io;
  if (!io.checkpoint_write) return;
  const std::vector<int> steps = checkpoint_steps(model);
  if (steps.empty()) throw std::runtime_error("Checkpointing has been turned on but no checkpoint times have been specified.");
  const std::vector<std::string> names = checkpoint_field_names(model);
  setup.legacy_checkpoint_fields = legacy_checkpoint_domains(model);
  for (const int step : steps) {
    lfric::io::XiosSetup::CheckpointFile f;
    f.id = checkpoint_id(model, step);
    f.path = checkpoint_path(model, step);
    f.step = step;
    f.fields = names;
    setup.checkpoint_files.push_back(std::move(f));
  }
}

void checkpoint_setup_input(const Model& model, io::XiosSetup& setup) {
  if (!starts_from_checkpoint(model)) return;
  lfric::io::XiosSetup::ReadFile f;
  f.id = "lfric_checkpoint_read";
  if (model.config.io.checkpoint_read) {
    const int previous = model.config.time.timestep_start - 1;
    f.path = checkpoint_path(model, previous);
    f.freq_ts = previous;
  } else {
    f.path = model.settings.checkpoint_dump.path;  // (no frequency is given: the XML's)
  }
  f.field_group_id = "checkpoint_fields";
  f.cf = true;
  setup.read_files.push_back(std::move(f));
  setup.restart_fields = checkpoint_field_names(model);
  setup.legacy_checkpoint_fields = legacy_checkpoint_domains(model);
}

// ---------------------------------------------------------------------------
// Writing
// ---------------------------------------------------------------------------

void write_checkpoint(Model& model, const int timestep) {
  const Config::Io& io = model.config.io;
  if (!io.checkpoint_write) return;
  const std::vector<int> steps = checkpoint_steps(model);
  if (std::find(steps.begin(), steps.end(), timestep) == steps.end()) return;
  if (!model.output) throw std::runtime_error("checkpoint: writing needs use_xios_io");
  const std::string prefix = checkpoint_id(model, timestep) + "_";
  log_event("Writing checkpoint " + checkpoint_path(model, timestep));
  io::Output& out = *model.output;

  // split_complex_prognostics: the wind's horizontal and vertical parts
  const Field h_u(model.fs(FsKind::W2H), "h_u"), v_u(model.fs(FsKind::W2V), "v_u");
  if (!legacy_checkpoint(model)) split_w2_field(model, h_u, v_u, model.u);

  const char* mr_names[nummr] = {"m_v", "m_cl", "m_r", "m_s", "m_g", "m_ci"};
  const char* factor_names[num_moist_factors] = {"moist_dyn_gas_law_ref", "moist_dyn_total_mass_ref", "moist_dyn_water_ref"};
  for (const std::string& name : checkpoint_field_names(model)) {
    const std::string id = prefix + name;
    if (name == "theta") out.write(id, model.theta);
    else if (name == "rho") out.write(id, model.rho);
    else if (name == "exner") out.write(id, model.exner);
    else if (name == "u") out.write(id, model.u);  // (a legacy checkpoint)
    else if (name == "h_u") out.write(id, h_u);
    else if (name == "v_u") out.write(id, v_u);
    else if (name == "theta_ref") out.write(id, model.ref.theta);
    else if (name == "rho_ref") out.write(id, model.ref.rho);
    else if (name == "exner_ref") out.write(id, model.ref.exner);
    else if (name == "ageofair") out.write(id, ageofair_field(model));
    else if (name == "temperature_correction_rate") {
      if (!model.encorr) throw std::runtime_error("checkpoint: no energy correction state");
      const double rate = model.encorr->temperature_correction_rate;
      out.write_values(id, &rate, 1);
    } else {
      bool done = false;
      for (int i = 0; i < nummr && !done; ++i)
        if (name == mr_names[i]) {
          out.write(id, model.mr[i]);
          done = true;
        }
      for (int i = 0; i < num_moist_factors && !done; ++i)
        if (name == factor_names[i]) {
          out.write(id, model.ref.moist_dyn[i]);
          done = true;
        }
      if (done) continue;
      if (name.rfind("lbc_", 0) == 0 || name.rfind("boundary_", 0) == 0) {  // the analytic LBCs
        if (!model.lam) throw std::runtime_error("checkpoint: no limited-area fields for " + name);
        LamFields& lam = *model.lam;
        const auto split_out = [&](const Field& w2, const std::string& hname, const std::string& vname) {
          const Field h(model.fs(FsKind::W2H), hname), v(model.fs(FsKind::W2V), vname);
          split_w2_field(model, h, v, w2);
          out.write(prefix + hname, h);
          out.write(prefix + vname, v);
        };
        if (name == "lbc_theta") out.write(id, lam.lbc_theta);
        else if (name == "lbc_rho") out.write(id, lam.lbc_rho);
        else if (name == "lbc_exner") out.write(id, lam.lbc_exner);
        else if (name == "lbc_h_u") split_out(lam.lbc_u, "lbc_h_u", "lbc_v_u");
        else if (name == "boundary_h_u_diff") split_out(lam.boundary_u_diff, "boundary_h_u_diff", "boundary_v_u_diff");
        else if (name == "boundary_h_u_driving") split_out(lam.boundary_u_driving, "boundary_h_u_driving", "boundary_v_u_driving");
        else if (name == "lbc_v_u" || name == "boundary_v_u_diff" || name == "boundary_v_u_driving") continue;  // (written with the h_u)
        else {
          bool found = false;
          for (int i = 0; i < nummr && !found; ++i)
            if (name == std::string("lbc_") + mr_names[i]) {
              out.write(id, lam.lbc_mr[i]);
              found = true;
            }
          if (!found) throw std::runtime_error("checkpoint: no limited-area field " + name);
        }
        continue;
      }
      if (is_persistor_value(name)) {
        if (!model.atm) throw std::runtime_error("checkpoint: no physics for " + name);
        const std::vector<double> values = model.atm->stph_value(name);
        out.write_values(id, values.data(), static_cast<int>(values.size()));
        continue;
      }
      if (!model.atm || !model.atm->store.has(name)) throw std::runtime_error("checkpoint: the port has no field " + name);
      atm::Store& store = model.atm->store_holding(name);  // (coarse_rad_aerosol: the climatology fields are on the aerosol mesh)
      const atm::Fld& f = store[name];
      if (f.empty) throw std::runtime_error("checkpoint: the field " + name + " is empty");
      const std::size_t ncell = static_cast<std::size_t>(store.ncells);
      const std::size_t count = f.count();
      if (ncell == 0 || count % ncell != 0) throw std::runtime_error("checkpoint: the size of " + name + " is not a multiple of the cells");
      const int vdim = static_cast<int>(count / ncell);
      if (f.is_int) {
        std::vector<double> values(count);
        for (std::size_t j = 0; j < count; ++j) values[j] = static_cast<double>(f.i[j]);
        out.write_columns(id, values.data(), vdim, store.nowned);
      } else {
        out.write_columns(id, f.r.data(), vdim, store.nowned);
      }
    }
  }
}

// ---------------------------------------------------------------------------
// The reference state
// ---------------------------------------------------------------------------

void save_reference_state(Model& model, const Field& theta, const Field& rho, const Field& exner) {
  if (!model.config.io.checkpoint_write) return;
  const bool flag = reference_flag(model);
  if (!flag) return;
  if (!model.ref.theta.is_initialised()) {
    model.ref.theta = Field(theta.fs_ptr(), "theta_ref");
    model.ref.rho = Field(rho.fs_ptr(), "rho_ref");
    model.ref.exner = Field(exner.fs_ptr(), "exner_ref");
    for (Field& f : model.ref.moist_dyn) f = Field(model.moist_dyn[0].fs_ptr(), "moist_dyn_ref");
  }
  for (int i = 0; i < num_moist_factors; ++i) builtins::setval_X(model.ref.moist_dyn[i], model.moist_dyn[i]);
  builtins::setval_X(model.ref.theta, theta);
  builtins::setval_X(model.ref.rho, rho);
  builtins::setval_X(model.ref.exner, exner);
}

bool restart_needs_reference_operators(const Model& model) {
  if (!model.config.io.checkpoint_read) return false;
  const int freq = static_cast<int>(std::lround(model.settings.si.reference_reset_time / model.settings.dt));
  return (model.config.time.timestep_start - 1) % freq != 0;
}

// ---------------------------------------------------------------------------
// Reading
// ---------------------------------------------------------------------------

namespace {

// read_checkpoint's read of one field: read_field_generic of "restart_<name>" (lfric_xios_read_mod).
void restart_read(Model& model, const std::string& name, const Field& f) {
  log_event("Reading UGRID checkpoint for " + name);
  model.output->read_field("restart_" + name, f);
}

// gungho_init_fields' checkpoint branch through XIOS: the prognostics, combine_complex_prognostics and moist_dyn_factors.
void read_checkpoint_prognostics_xios(Model& model) {
  if (!model.output) throw std::runtime_error("checkpoint: reading a checkpoint needs use_xios_io");
  const std::vector<std::string> names = checkpoint_field_names(model);
  const auto listed = [&](const std::string& n) { return std::find(names.begin(), names.end(), n) != names.end(); };
  restart_read(model, "theta", model.theta);
  restart_read(model, "rho", model.rho);
  restart_read(model, "exner", model.exner);
  const char* mr_names[nummr] = {"m_v", "m_cl", "m_r", "m_s", "m_g", "m_ci"};
  for (int i = 0; i < nummr; ++i) restart_read(model, mr_names[i], model.mr[i]);
  if (listed("u")) {  // (a legacy checkpoint)
    restart_read(model, "u", model.u);
  } else {
    const Field h_u(model.fs(FsKind::W2H), "h_u"), v_u(model.fs(FsKind::W2V), "v_u");
    restart_read(model, "h_u", h_u);
    restart_read(model, "v_u", v_u);
    const FfslMeshConstants& c = get_ffsl_mesh_constants(model);
    psy::invoke(sci_k::combine_w2_field_kernel<>{}, model.u, h_u, v_u, psy::read_only(c.face_selector_ew, *c.w3_2d),
                psy::read_only(c.face_selector_ns, *c.w3_2d));
    model.u.set_dirty();
  }
  if (listed("ageofair")) restart_read(model, "ageofair", ageofair_field(model));
  moist_dyn_factors(model);
  if (listed("theta_ref")) {
    const char* factor_names[num_moist_factors] = {"moist_dyn_gas_law_ref", "moist_dyn_total_mass_ref", "moist_dyn_water_ref"};
    model.ref.theta = Field(model.fs(FsKind::Wtheta), "theta_ref");
    model.ref.rho = Field(model.fs(FsKind::W3), "rho_ref");
    model.ref.exner = Field(model.fs(FsKind::W3), "exner_ref");
    restart_read(model, "theta_ref", model.ref.theta);
    restart_read(model, "rho_ref", model.ref.rho);
    restart_read(model, "exner_ref", model.ref.exner);
    for (int i = 0; i < num_moist_factors; ++i) {
      model.ref.moist_dyn[i] = Field(model.fs(FsKind::Wtheta), factor_names[i]);
      restart_read(model, factor_names[i], model.ref.moist_dyn[i]);
    }
  }
}

}  // namespace

void read_checkpoint_prognostics(Model& model) {
  read_checkpoint_prognostics_xios(model);
}

void read_checkpoint_encorr(Model& model) {
  if (!model.encorr) return;
  // checkpoint_read_r_def_value of restart_temperature_correction_rate
  model.encorr->temperature_correction_rate = model.output->recv("restart_temperature_correction_rate", 1)[0];
}

void read_checkpoint_physics(Model& model) {
  if (!model.atm) return;
  atm::Store& store = model.atm->store;
  const std::vector<std::string> names = checkpoint_field_names(model);
  static const std::vector<std::string> prognostic = {"theta", "u", "h_u", "v_u", "rho", "exner", "theta_ref", "rho_ref", "exner_ref",
                                                      "m_v", "m_cl", "m_r", "m_s", "m_g", "m_ci", "moist_dyn_gas_law_ref",
                                                      "moist_dyn_total_mass_ref", "moist_dyn_water_ref", "ageofair", "temperature_correction_rate"};
  for (const std::string& name : names) {
    if (std::find(prognostic.begin(), prognostic.end(), name) != prognostic.end()) continue;
    // the analytic LBC fields are made again from the restart state after the checkpoint is read (init_lbcs_analytic_alg)
    if (name.rfind("lbc_", 0) == 0 || name.rfind("boundary_", 0) == 0) continue;
    if (name == "flash_potential" && !store.has(name)) {  // made on first use in a run (init_electric_fields_alg: zero)
      atm::Fld& nf = store.create_2d("flash_potential", 1);
      std::fill(nf.r.begin(), nf.r.end(), 0.0);
    }
    if (name == "blpert_rand_fld" || name == "blpert_flag") {  // the perturbations' state: made on first use in a run
      if (!store.has("blpert_flag")) {
        atm::Store::setval(store.create_like("blpert_rand_fld", store["zh"]), 0.0);
        atm::Store::setval(store.create_like("blpert_flag", store["ntml"]), std::int32_t(0));
      }
    }
    if (is_persistor_value(name)) {  // gungho_init_fields: the random seed and the SPT and SKEB arrays
      if (!model.config.io.checkpoint_read) continue;  // (a new run from a checkpoint dump makes its own)
      // checkpoint_read_integer_value (the seed: int() of the reals) or checkpoint_read_r_def_value, of the io_value's size
      const int n = static_cast<int>(model.atm->stph_value(name).size());
      std::vector<double> v = model.output->recv("restart_" + name, n);
      if (name == "random_seed")
        for (double& x : v) x = static_cast<double>(static_cast<std::int32_t>(x));
      model.atm->stph_set_value(name, v);
      continue;
    }
    if (!store.has(name)) throw std::runtime_error("checkpoint: the port has no field " + name);
    atm::Store& holder = model.atm->store_holding(name);  // (coarse_rad_aerosol: the climatology fields are on the aerosol mesh)
    atm::Fld& f = holder[name];
    if (f.empty) throw std::runtime_error("checkpoint: the field " + name + " is empty");
    // read_checkpoint: read_field_generic of restart_<name> into the owned columns (the halo columns are left as they
    // were: the Fortran's are dirty)
    log_event("Reading UGRID checkpoint for " + name);
    const std::size_t block = f.count() / static_cast<std::size_t>(holder.ncells);
    std::vector<double> v(block * static_cast<std::size_t>(holder.nowned));
    model.output->read_columns("restart_" + name, v.data(), static_cast<int>(block), holder.nowned);
    for (std::size_t j = 0; j < v.size(); ++j) {
      if (f.is_int) f.i[j] = static_cast<std::int32_t>(v[j]);  // (int())
      else f.r[j] = v[j];
    }
  }
}

}  // namespace gungho_model
