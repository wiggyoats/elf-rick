// Checkpoint and restart (see checkpoint.hpp).
#include "apps/gungho_model/checkpoint.hpp"

#include <netcdf.h>

#include <Kokkos_Core.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

#include "apps/gungho_model/atm_fields.hpp"
#include "apps/gungho_model/atm_physics.hpp"
#include "apps/gungho_model/chemistry_fields.hpp"
#include "apps/gungho_model/energy_correction.hpp"
#include "apps/gungho_model/tracer_transport.hpp"
#include "apps/gungho_model/ffsl.hpp"
#include "apps/gungho_model/gungho_model.hpp"
#include "apps/gungho_model/lam.hpp"
#include "apps/gungho_model/split_combine_w2_field_kernels.hpp"
#include "infrastructure/invoke.hpp"
#include "infrastructure/log.hpp"
#include "infrastructure/namelist.hpp"
#include "science/builtins.hpp"

namespace gungho_model {

using namespace lfric;

namespace {

[[noreturn]] void not_ported(const std::string& what) {
  throw std::runtime_error("checkpoint: " + what + " is not ported");
}

void check(const int status, const std::string& what) {
  if (status != NC_NOERR) throw std::runtime_error("checkpoint: NetCDF error (" + what + "): " + nc_strerror(status));
}

// A variable of a checkpoint file: its dimensions and values.
struct Variable {
  std::vector<std::size_t> dims;
  std::vector<double> values;
};

Variable read_variable(const std::string& path, const std::string& name) {
  int ncid = 0, varid = 0, ndims = 0;
  check(nc_open(path.c_str(), NC_NOWRITE, &ncid), "open " + path);
  check(nc_inq_varid(ncid, name.c_str(), &varid), "variable " + name + " of " + path);
  check(nc_inq_varndims(ncid, varid, &ndims), name);
  int dimids[NC_MAX_VAR_DIMS];
  check(nc_inq_vardimid(ncid, varid, dimids), name);
  Variable v;
  std::size_t n = 1;
  for (int d = 0; d < ndims; ++d) {
    std::size_t len = 0;
    check(nc_inq_dimlen(ncid, dimids[d], &len), name);
    v.dims.push_back(len);
    n *= len;
  }
  v.values.resize(n);
  check(nc_get_var_double(ncid, varid, v.values.data()), name);
  check(nc_close(ncid), "close");
  return v;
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

std::string checkpoint_read_path(const Model& model) {
  return checkpoint_path(model, model.config.time.timestep_start - 1) + ".nc";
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
  if (c.io.checkpoint_read && (first - 1) % freq == 0 && last % freq != 0) flag = false;
  return flag;
}

// The flag of a radiation-type field that is only calculated every n steps (the "_rts" fields, radaer, cosp): the run's
// first step starts, or its last ends, off a calculation step.
bool cadence_flag(const Model& model, const int n) {
  const Config& c = model.config;
  const int first = c.time.timestep_start, last = c.time.timestep_end;
  bool flag = (first - 1) % n != 0 || last % n != 0;
  if (c.io.checkpoint_read && (first - 1) % n == 0 && last % n != 0) flag = false;
  return flag;
}

}  // namespace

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
  add({"theta", "h_u", "v_u", "rho", "exner"});
  if (refs) add({"theta_ref", "rho_ref", "exner_ref"});
  add({"m_v", "m_cl", "m_r", "m_s", "m_g", "m_ci"});
  if (refs) add({"moist_dyn_gas_law_ref", "moist_dyn_total_mass_ref", "moist_dyn_water_ref"});
  if (st.transport.transport_ageofair) add({"ageofair"});

  // ---- the persistor's values (gungho_model_mod) ----
  if (cfg.s("energy_correction", "encorr_usage", "none") != "none") add({"temperature_correction_rate"});
  if (sec("stochastic_physics") == "um") {
    if (cfg.b("stochastic_physics", "use_random_parameters")) not_ported("the random parameters' state");
    const bool spt = cfg.b("stochastic_physics", "use_spt"), skeb = cfg.b("stochastic_physics", "use_skeb");
    if (!spt && !skeb && cfg.s("stochastic_physics", "blpert_type", "off") == "off") not_ported("the random seed of a run with neither SPT, SKEB nor blpert");
    add({"random_seed"});
    if (spt) add({"spt_spectral_coeffc", "spt_spectral_coeffs", "spt_power_law"});
    if (skeb) add({"skeb_spectral_coeffc", "skeb_spectral_coeffs", "skeb_power_law"});
  }
  if (cfg.b("esm_couple", "l_esm_couple")) not_ported("the coupling fields");
  // the lateral boundary fields (create_lbcs_mod process_lbc_fields: checkpointed with analytic LBCs only; those read from a file
  // are re-read at the restart date)
  if (st.lam.on) {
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
  if (cfg.s("blayer", "bl_scheme", "Kprof") == "HoC") not_ported("the HoC boundary layer's fields");
  if (cfg.b("aerosol", "easyaerosol_sw") || cfg.b("aerosol", "easyaerosol_lw")) not_ported("EasyAerosol");
  if (cfg.b("multires_coupling", "coarse_rad_aerosol")) not_ported("coarse_rad_aerosol");
  if (cfg.s("specified_surface", "surf_temp_forcing", "off") == "int_flux") not_ported("internal_flux");
  if (cfg.b("jules_surface", "l_urban2t")) not_ported("the two-tile urban fields");
  const std::string chem = cfg.s("chemistry", "chem_scheme", "none");
  const bool glomap_um = sec("aerosol") == "um";
  const std::string glomap = cfg.s("aerosol", "glomap_mode", "climatology");
  const bool strat = chem == "strattrop" || chem == "strat_test";
  const bool ukca = glomap_um && glomap == "ukca";
  // offline oxidants are checkpointed (with empty fields otherwise) when GLOMAP-mode runs with UKCA; with another aerosol scheme the
  // Fortran's empty h2o2_limit would be a field to check
  if (chem == "offline_ox" && !ukca) not_ported("offline oxidants without glomap_mode 'ukca'");
  if (ukca && cfg.s("aerosol", "emissions", "GC3") == "GC3") not_ported("the GC3 emissions' fields");
  for (const char* g : {"ch4", "co", "co2", "hcn", "he", "n2", "o2", "cs", "k", "li", "na", "rb", "tio", "vo", "h2", "nh3", "n2o", "so2"}) {
    const std::string opt = cfg.s("radiative_gases", (std::string(g) + "_rad_opt").c_str(), "off");
    if (opt == "ancil" || opt == "prognostic") not_ported(std::string("the radiatively active gas ") + g);
  }
  {
    const std::string h2o = cfg.s("radiative_gases", "h2o_rad_opt", "off");
    if (h2o == "ancil" || (h2o == "prognostic" && st.moisture_formulation == "dry")) not_ported("the radiatively active gas h2o");
    if (cfg.s("radiative_gases", "o3_rad_opt", "off") == "prognostic") not_ported("the radiatively active gas o3");
  }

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
    if (cfg.b("section_choice", "iau_sst")) not_ported("sea_surf_temp_pert");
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
  if (ukca) add({"h2o2", "o3", "no3", "oh", "ho2", "dms", "so2", "h2so4", "dmso", "monoterpene", "secondary_organic"});
  if (ukca && chem == "offline_ox") add({"h2o2_limit"});
  // the aerosol scheme's 2D and 3D fields
  if (ukca)
    add({"dms_conc_ocean", "emiss_bc_biofuel", "emiss_bc_fossil", "emiss_dms_land", "emiss_monoterp", "emiss_om_biofuel", "emiss_om_fossil",
         "emiss_so2_low", "emiss_bc_biomass_high", "emiss_bc_biomass_low", "emiss_om_biomass_high", "emiss_om_biomass_low", "surf_wetness",
         "emiss_so2_nat"});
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
  if (!model.config.io.checkpoint_read) return;
  const int previous = model.config.time.timestep_start - 1;
  lfric::io::XiosSetup::ReadFile f;
  f.id = "lfric_checkpoint_read";
  f.path = checkpoint_path(model, previous);
  f.freq_ts = previous;
  f.field_group_id = "checkpoint_fields";
  f.cf = true;
  setup.read_files.push_back(std::move(f));
  setup.restart_fields = checkpoint_field_names(model);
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
  split_w2_field(model, h_u, v_u, model.u);

  const char* mr_names[nummr] = {"m_v", "m_cl", "m_r", "m_s", "m_g", "m_ci"};
  const char* factor_names[num_moist_factors] = {"moist_dyn_gas_law_ref", "moist_dyn_total_mass_ref", "moist_dyn_water_ref"};
  for (const std::string& name : checkpoint_field_names(model)) {
    const std::string id = prefix + name;
    if (name == "theta") out.write(id, model.theta);
    else if (name == "rho") out.write(id, model.rho);
    else if (name == "exner") out.write(id, model.exner);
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
      const atm::Fld& f = model.atm->store[name];
      const atm::Store& store = model.atm->store;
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

// A field of the model's spaces from a variable of the file: (levels, cells) for W3, Wtheta and W2V, (levels, edges) for W2H.
Field field_from_file(const Model& model, const std::string& path, const std::string& name, const FsKind kind) {
  const Variable v = read_variable(path, name);
  const std::shared_ptr<const FunctionSpace> fs = const_cast<Model&>(model).fs(kind);
  const Mesh& mesh = fs->mesh();
  const LocalMesh& lm = mesh.local_mesh();
  const int nlayers = mesh.nlayers();
  const int expected = (kind == FsKind::Wtheta || kind == FsKind::W2V) ? nlayers + 1 : nlayers;
  if (v.dims.size() != 2 || static_cast<int>(v.dims[0]) != expected)
    throw std::runtime_error("checkpoint: " + name + " has not the levels of its space");
  const std::size_t nglobal = v.dims[1];
  const int nlev = expected;
  Field f(fs, name);
  Kokkos::View<r_def*, Kokkos::HostSpace> h("checkpoint", f.data().extent(0));
  Kokkos::deep_copy(h, 0.0);
  if (kind == FsKind::W2H) {
    for (int cell = 0; cell < mesh.ncells_2d(); ++cell)
      for (int e = 0; e < 4; ++e) {
        const std::size_t gid = static_cast<std::size_t>(lm.edge_gid[lm.edge_on_cell[cell][e]]);
        const int base = fs->dofmap_host(cell, e);
        if (gid >= nglobal) throw std::runtime_error("checkpoint: " + name + " has too few edges");
        for (int k = 0; k < nlev; ++k) h(base + k) = v.values[static_cast<std::size_t>(k) * nglobal + gid];
      }
  } else {
    if (nglobal != static_cast<std::size_t>(lm.ncells_global))
      throw std::runtime_error("checkpoint: " + name + " has " + std::to_string(nglobal) + " cells, the mesh " +
                               std::to_string(lm.ncells_global));
    for (int cell = 0; cell < mesh.ncells_2d(); ++cell) {
      const std::size_t gid = static_cast<std::size_t>(mesh.gid_from_lid(cell));
      const int base = fs->dofmap_host(cell, 0);
      for (int k = 0; k < nlev; ++k) h(base + k) = v.values[static_cast<std::size_t>(k) * nglobal + gid];
    }
  }
  Kokkos::deep_copy(f.data(), h);
  f.set_dirty();
  return f;
}

void copy_into(const Field& dst, const Field& src) {
  builtins::setval_X(dst, src);
  dst.set_dirty();
}

}  // namespace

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
  {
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

void read_checkpoint_prognostics_netcdf(Model& model);

// LFRIC_READ_DUMP: the owned values of the prognostics a restart filled.
void dump_restart_prognostics(Model& model) {
  const char* mr_names[nummr] = {"m_v", "m_cl", "m_r", "m_s", "m_g", "m_ci"};
  io::dump_read_field("restart", "theta", model.theta);
  io::dump_read_field("restart", "rho", model.rho);
  io::dump_read_field("restart", "exner", model.exner);
  for (int i = 0; i < nummr; ++i) io::dump_read_field("restart", mr_names[i], model.mr[i]);
  io::dump_read_field("restart", "u", model.u);
  if (model.ref.theta.is_initialised()) {
    io::dump_read_field("restart", "theta_ref", model.ref.theta);
    io::dump_read_field("restart", "rho_ref", model.ref.rho);
    io::dump_read_field("restart", "exner_ref", model.ref.exner);
    for (int i = 0; i < num_moist_factors; ++i) io::dump_read_field("restart", "moist_dyn_ref" + std::to_string(i), model.ref.moist_dyn[i]);
  }
}

}  // namespace

void read_checkpoint_prognostics(Model& model) {
  if (read_with_netcdf()) read_checkpoint_prognostics_netcdf(model);
  else read_checkpoint_prognostics_xios(model);
  dump_restart_prognostics(model);
}

namespace {

void read_checkpoint_prognostics_netcdf(Model& model) {
  const std::string path = checkpoint_read_path(model);
  log_event("Reading checkpoint " + path);
  const std::vector<std::string> names = checkpoint_field_names(model);
  const auto listed = [&](const std::string& n) { return std::find(names.begin(), names.end(), n) != names.end(); };
  copy_into(model.theta, field_from_file(model, path, "theta", FsKind::Wtheta));
  copy_into(model.rho, field_from_file(model, path, "rho", FsKind::W3));
  copy_into(model.exner, field_from_file(model, path, "exner", FsKind::W3));
  const char* mr_names[nummr] = {"m_v", "m_cl", "m_r", "m_s", "m_g", "m_ci"};
  for (int i = 0; i < nummr; ++i) copy_into(model.mr[i], field_from_file(model, path, mr_names[i], FsKind::Wtheta));
  // combine_complex_prognostics: the wind from its horizontal and vertical parts
  {
    const Field h_u = field_from_file(model, path, "h_u", FsKind::W2H);
    const Field v_u = field_from_file(model, path, "v_u", FsKind::W2V);
    const FfslMeshConstants& c = get_ffsl_mesh_constants(model);
    psy::invoke(sci_k::combine_w2_field_kernel<>{}, model.u, h_u, v_u, psy::read_only(c.face_selector_ew, *c.w3_2d),
                psy::read_only(c.face_selector_ns, *c.w3_2d));
    model.u.set_dirty();
  }
  // the age of air (init_ageofair zeroes it, the checkpoint overwrites)
  if (listed("ageofair")) copy_into(ageofair_field(model), field_from_file(model, path, "ageofair", FsKind::W3));
  // moist_dyn_factors_alg
  moist_dyn_factors(model);
  if (listed("theta_ref")) {
    const char* factor_names[num_moist_factors] = {"moist_dyn_gas_law_ref", "moist_dyn_total_mass_ref", "moist_dyn_water_ref"};
    model.ref.theta = field_from_file(model, path, "theta_ref", FsKind::Wtheta);
    model.ref.rho = field_from_file(model, path, "rho_ref", FsKind::W3);
    model.ref.exner = field_from_file(model, path, "exner_ref", FsKind::W3);
    for (int i = 0; i < num_moist_factors; ++i) model.ref.moist_dyn[i] = field_from_file(model, path, factor_names[i], FsKind::Wtheta);
  }
}

}  // namespace

void read_checkpoint_encorr(Model& model) {
  if (!model.encorr) return;
  if (!read_with_netcdf()) {
    // checkpoint_read_r_def_value of restart_temperature_correction_rate
    model.encorr->temperature_correction_rate = model.output->recv("restart_temperature_correction_rate", 1)[0];
    return;
  }
  const Variable v = read_variable(checkpoint_read_path(model), "temperature_correction_rate");
  if (v.values.size() != 1) throw std::runtime_error("checkpoint: temperature_correction_rate has not one value");
  model.encorr->temperature_correction_rate = v.values[0];
}

void read_checkpoint_physics(Model& model) {
  if (!model.atm) return;
  const std::string path = checkpoint_read_path(model);
  atm::Store& store = model.atm->store;
  const std::vector<std::string> names = checkpoint_field_names(model);
  static const std::vector<std::string> prognostic = {"theta", "h_u", "v_u", "rho", "exner", "theta_ref", "rho_ref", "exner_ref",
                                                      "m_v", "m_cl", "m_r", "m_s", "m_g", "m_ci", "moist_dyn_gas_law_ref",
                                                      "moist_dyn_total_mass_ref", "moist_dyn_water_ref", "ageofair", "temperature_correction_rate"};
  const Mesh& mesh = model.fs(FsKind::W3)->mesh();
  const std::size_t nglobal = static_cast<std::size_t>(mesh.local_mesh().ncells_global);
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
      if (read_with_netcdf()) {
        model.atm->stph_set_value(name, read_variable(path, name).values);
      } else {
        // checkpoint_read_integer_value (the seed: int() of the reals) or checkpoint_read_r_def_value, of the io_value's size
        const int n = static_cast<int>(model.atm->stph_value(name).size());
        std::vector<double> v = model.output->recv("restart_" + name, n);
        if (name == "random_seed")
          for (double& x : v) x = static_cast<double>(static_cast<std::int32_t>(x));
        model.atm->stph_set_value(name, v);
      }
      continue;
    }
    if (!store.has(name)) throw std::runtime_error("checkpoint: the port has no field " + name);
    atm::Fld& f = store[name];
    if (f.empty) throw std::runtime_error("checkpoint: the field " + name + " is empty");
    if (!read_with_netcdf()) {
      // read_checkpoint: read_field_generic of restart_<name> into the owned columns (the halo columns are left as they
      // were: the Fortran's are dirty)
      log_event("Reading UGRID checkpoint for " + name);
      const std::size_t block = f.count() / static_cast<std::size_t>(store.ncells);
      std::vector<double> v(block * static_cast<std::size_t>(store.nowned));
      model.output->read_columns("restart_" + name, v.data(), static_cast<int>(block), store.nowned);
      for (std::size_t j = 0; j < v.size(); ++j) {
        if (f.is_int) f.i[j] = static_cast<std::int32_t>(v[j]);  // (int())
        else f.r[j] = v[j];
      }
      continue;
    }
    const Variable v = read_variable(path, name);
    if (v.dims.empty() || v.dims.back() != nglobal) throw std::runtime_error("checkpoint: " + name + " has not the cells of the mesh");
    const std::size_t ncell = static_cast<std::size_t>(store.ncells);
    const std::size_t block = f.count() / ncell;
    std::size_t vdim = 1;
    for (std::size_t d = 0; d + 1 < v.dims.size(); ++d) vdim *= v.dims[d];
    if (vdim != block) throw std::runtime_error("checkpoint: " + name + " has " + std::to_string(vdim) + " values per cell, the port's field " + std::to_string(block));
    for (int cell = 0; cell < store.ncells; ++cell) {
      const std::size_t gid = static_cast<std::size_t>(mesh.gid_from_lid(cell));
      for (std::size_t i = 0; i < block; ++i) {
        const double x = v.values[i * nglobal + gid];
        if (f.is_int) f.i[static_cast<std::size_t>(cell) * block + i] = static_cast<std::int32_t>(std::lround(x));
        else f.r[static_cast<std::size_t>(cell) * block + i] = x;
      }
    }
  }
  // LFRIC_READ_DUMP: the owned columns of the physics fields a restart filled
  for (const std::string& name : names) {
    if (std::find(prognostic.begin(), prognostic.end(), name) != prognostic.end()) continue;
    if (name.rfind("lbc_", 0) == 0 || name.rfind("boundary_", 0) == 0) continue;  // (made again after the read, not in the store)
    if (is_persistor_value(name)) {
      const std::vector<double> v = model.atm->stph_value(name);
      io::dump_read_values("restart", name, v.data(), v.size());
      continue;
    }
    const atm::Fld& f = store[name];
    const std::size_t n = f.count() / static_cast<std::size_t>(store.ncells) * static_cast<std::size_t>(store.nowned);
    std::vector<double> v(n);
    for (std::size_t j = 0; j < n; ++j) v[j] = f.is_int ? static_cast<double>(f.i[j]) : f.r[j];
    io::dump_read_values("restart", name, v.data(), n);
  }
}

}  // namespace gungho_model
