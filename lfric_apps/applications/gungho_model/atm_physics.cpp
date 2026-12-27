#include "science/physics_schemes/um/modules/aerosol_config_mod.hpp"
#include "applications/gungho_model/chemistry_fields.hpp"
#include "interfaces/physics_schemes_interface/kernel/flexchem_bs1999.hpp"
#include "applications/gungho_model/atm_physics.hpp"
#include "applications/gungho_model/checkpoint.hpp"
#include "applications/gungho_model/diagnostic_requests.hpp"
#include "applications/gungho_model/nudging.hpp"
#include "applications/gungho_model/ancil.hpp"
#include "applications/gungho_model/energy_correction.hpp"
#include "science/physics_schemes/um/modules/level_heights_mod.hpp"
#include "applications/gungho_model/leonard.hpp"
#include "science/physics_schemes/um/modules/pc2_checks_options_mod.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"
#include "applications/gungho_model/smagorinsky.hpp"
#include "applications/gungho_model/start_dump.hpp"
#include "infrastructure/parallel.hpp"

#include <set>
#include <algorithm>
#include <array>
#include <cstdio>
#include <cmath>
#include "science/physics_schemes/um/modules/conversions_mod.hpp"
#include <limits>
#include <cstdlib>
#include <stdexcept>

#include "applications/gungho_model/physics.hpp"
#include "support/fortran.hpp"
#include "interfaces/jules_interface/modules/jules_control_init_mod.hpp"
#include "jules/modules/jules_soil_mod.hpp"
#include "interfaces/socrates_interface/modules/socrates_init_mod.hpp"
#include "interfaces/socrates_interface/modules/um_physics_init_mod.hpp"
#include "interfaces/socrates_interface/socrates_setup.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_psd_mod.hpp"
#include "science/physics_schemes/um/modules/cderived_mod.hpp"
#include "applications/gungho_model/column_physics.hpp"
#include "support/fortran_format.hpp"
#include "components/science/builtins.hpp"
#include "science/gungho/dynamics_kernels.hpp"
#include "science/gungho/idealised.hpp"
#include "components/science/operators.hpp"

namespace gungho_model {

lfric::Field compute_detj_at_w3_shifted(Model& model);  // transport.cpp

namespace {
// seconds into the day of the calendar origin ('YYYY-MM-DD hh:mm:ss')
long origin_sod(const std::string& origin) {
  int y, mo, d, h = 0, mi = 0, se = 0;
  if (std::sscanf(origin.c_str(), "%d-%d-%d %d:%d:%d", &y, &mo, &d, &h, &mi, &se) < 3) return 0;
  return long(h) * 3600 + long(mi) * 60 + se;
}

// The date the model clock starts at (XIOS's start date): the dates of a step are this plus the steps' seconds. It is
// the calendar origin when no start is set (every case but the ones that start later than their origin).
std::string calendar_start(const lfric::NamelistFile& nml) {
  return nml.get_string("time", "calendar_start", nml.get_string("time", "calendar_origin"));
}

// The seconds from the midnight of the calendar origin's date to the start date, the offset of gas_calc_all's model seconds
// (which count from the origin date) at the first step.
double gas_start_offset(const lfric::NamelistFile& nml) {
  const auto parts = [](const std::string& d, int& y, int& mo, int& dd) {
    if (std::sscanf(d.c_str(), "%d-%d-%d", &y, &mo, &dd) != 3) throw std::runtime_error("atm physics: calendar date " + d);
  };
  const auto days = [](int yy, int mm, int dd) {
    yy -= mm <= 2;
    const long era = (yy >= 0 ? yy : yy - 399) / 400;
    const long yoe = yy - era * 400;
    const long doy = (153 * (mm + (mm > 2 ? -3 : 9)) + 2) / 5 + dd - 1;
    return era * 146097 + yoe * 365 + yoe / 4 - yoe / 100 + doy;
  };
  int y0, m0, d0, y1, m1, d1;
  parts(nml.get_string("time", "calendar_origin"), y0, m0, d0);
  const std::string start = calendar_start(nml);
  parts(start, y1, m1, d1);
  return double(days(y1, m1, d1) - days(y0, m0, d0)) * 86400.0 + double(origin_sod(start));
}
}  // namespace

namespace {
#include "applications/gungho_model/atm_sites.inc"  // (layout_table, init_table)

using atm::Sc;

// The value of an init_*_fields setval_c argument.
double init_value(const std::string& v, const lfric::NamelistFile& nml) {
  if (v == "rmdi") return -32768.0 * 32768.0;
  if (v == "pi_by_two") return 1.5707963267948966;
  // (kappai keeps the JULES module's default when the namelist is absent)
  if (v == "default_conductivity")
    return 2.0 * (nml.raw("jules_sea_seaice", "kappai") ? nml.get_real("jules_sea_seaice", "kappai") : 2.09) / 0.1;  // c_kappai: de
  // (the cloud namelist items missing from the file keep the configuration module's rmdi)
  if (v == "cloud_horizontal_liq_fsd" || v == "cloud_horizontal_ice_fsd")
    return nml.raw("cloud", v) ? nml.get_real("cloud", v) : -32768.0 * 32768.0;
  if (v == "internal_flux_value") return nml.get_real("specified_surface", "internal_flux_value");
  char* end = nullptr;
  const double x = std::strtod(v.c_str(), &end);
  if (end == v.c_str() || *end != '\0') throw std::runtime_error("atm init: value '" + v + "' not ported");
  return x;
}

// The conditions of init_*_fields' setval_c calls that hold in a run of this
// configuration (checked on use: an unknown condition on a field that is
// held throws).
bool init_condition(const std::string& c, const lfric::NamelistFile& nml) {
  if (c.empty()) return true;
  // init_aerosol_fields: its chain of options (GLOMAP-mode UKCA, the GLOMAP climatology or dust_and_clim,
  // RADAER only, else), as gen_atm_sites.py writes the branches: each row's branch is told by its prefix (the
  // generator's strings for the later branches hold only when the earlier ones are false).
  if (c.find("aerosol == aerosol_um") != std::string::npos || c == "glomap_mode == glomap_mode_ukca") {
    const bool um = nml.get_string("section_choice", "aerosol", "none") == "um";
    const std::string gm = nml.get_string("aerosol", "glomap_mode", "climatology");
    if (c == "glomap_mode == glomap_mode_ukca") return gm == "ukca";
    if (c == "aerosol == aerosol_um && murk_prognostic") return um && nml.get_logical("aerosol", "murk_prognostic", false);
    if (c == "aerosol == aerosol_um && !(murk_prognostic) && murk")
      return um && !nml.get_logical("aerosol", "murk_prognostic", false) && nml.get_logical("aerosol", "murk", false);
    // (aerosol 'none': the else branch, as before; its nested aerosol == aerosol_um rows are on empty fields)
    if (!um) return c.rfind("!(!(!(", 0) == 0;
    const int branch = gm == "ukca" ? 0 : (gm == "climatology" || gm == "dust_and_clim") ? 1
                       : nml.get_logical("aerosol", "l_radaer", false) ? 2 : 3;
    if (c.rfind("aerosol == aerosol_um .and.", 0) == 0) return branch == 0;
    if (c.rfind("!(!(!(", 0) == 0) return branch == 3;  // (and, nested, aerosol == aerosol_um: true here)
    if (c.rfind("!(!(", 0) == 0) return branch == 2;
    if (c.rfind("!(aerosol", 0) == 0) return branch == 1;
    throw std::runtime_error("atm init: aerosol condition '" + c + "' not ported");
  }
  // init_chemistry_fields: "chem_scheme == chem_scheme_<a> .or. chem_scheme == chem_scheme_<b> ..."
  if (c.find("chem_scheme == chem_scheme_") != std::string::npos) {
    const std::string cs = nml.get_string("chemistry", "chem_scheme", "none");
    if (cs != "none" && cs != "offline_ox" && cs != "strattrop" && cs != "strat_test" && cs != "flexchem")
      throw std::runtime_error("atm init: chem_scheme '" + cs + "' is not ported");
    std::size_t at = 0;
    while ((at = c.find("chem_scheme == chem_scheme_", at)) != std::string::npos) {
      at += std::string("chem_scheme == chem_scheme_").size();
      std::size_t e = at;
      while (e < c.size() && (std::isalnum(static_cast<unsigned char>(c[e])) || c[e] == '_')) ++e;
      if (c.compare(at, e - at, cs) == 0) return true;
      at = e;
    }
    return false;
  }
  if (c == "l_conv_prog_dtheta") return nml.get_logical("convection", "l_conv_prog_dtheta", false);
  if (c == "l_conv_prog_dq") return nml.get_logical("convection", "l_conv_prog_dq", false);
  if (c == "l_conv_prog_precip")  // um_physics_init sets it with UM Gregory-Rowntree convection only
    return nml.get_string("section_choice", "convection", "none") == "um" &&
           nml.get_string("convection", "cv_scheme", "gregory_rowntree") == "gregory_rowntree";
  if (c == "l_mcr_precfrac") return nml.get_logical("microphysics", "l_mcr_precfrac", false);
  if (c == "microphysics_casim") return nml.get_logical("microphysics", "microphysics_casim", false);
  if (c == "l_urban2t") return nml.get_logical("jules_surface", "l_urban2t", false);
  // (inside the analytic-or-no-ancillaries branch, the l_urban2t one)
  if (c == "init_option == init_option_analytic .or. ancil_option == ancil_option_none && l_urban2t")
    return nml.get_logical("jules_surface", "l_urban2t", false) &&
           (nml.get_string("initialization", "init_option") == "analytic" || nml.get_string("initialization", "ancil_option") == "none");
  if (c.find("method /= method_no_timestepping") == 0) {
    // (boundary_layer is 'um' here) the bl_scheme select case of init_turbulence_fields_alg and its HoC conditions
    const std::string bls = nml.get_string("blayer", "bl_scheme", "Kprof");
    bool on = true;
    if (c.find("bl_scheme == bl_scheme_Kprof") != std::string::npos) on = on && bls == "Kprof";
    if (c.find("bl_scheme == bl_scheme_HoC") != std::string::npos) on = on && bls == "HoC";
    if (c.find("bdy_tke /= bdy_tke_deardorff") != std::string::npos)
      on = on && nml.get_string("blayer", "bdy_tke", "") != "deardorff";
    if (c.find("shcu_buoy") != std::string::npos) on = on && nml.get_logical("blayer", "shcu_buoy", false);
    return on;
  }
  if (c.find("surf_temp_forcing == surf_temp_forcing_int_flux") == 0) {  // init_surface_fields_alg's internal flux
    const bool uniform = nml.get_string("specified_surface", "internal_flux_method", "uniform") == "uniform";
    return nml.get_string("specified_surface", "surf_temp_forcing", "none") == "int_flux" &&
           uniform == (c.find("!(") == std::string::npos);
  }
  if (c == "o3_rad_opt == o3_rad_opt_profile && profile_size == 1" || c.find("shcu_buoy") != std::string::npos) return false;
  const bool analytic_or_no_ancil = nml.get_string("initialization", "init_option", "analytic") == "analytic" ||
                                    nml.get_string("initialization", "ancil_option", "none") == "none";
  if (c == "init_option == init_option_analytic .or. ancil_option == ancil_option_none") return analytic_or_no_ancil;
  if (c.find("surf_tile_fracs(ice) > 0.0_r_def") != std::string::npos) {
    if (!analytic_or_no_ancil) return false;
    // (the land ice tile of jules_surface_types, not a sea ice one)
    const auto f = nml.get_real_list("ideal_surface", "surf_tile_fracs");
    // (without the jules_surface_types namelist, the last tile)
    const int ice = nml.raw("jules_surface_types", "ice") ? nml.get_int("jules_surface_types", "ice") : int(f.size());
    return f.at(std::size_t(ice) - 1) > 0.0;
  }
  throw std::runtime_error("atm init: condition '" + c + "' not ported");
}

}  // namespace

// Which diagnostics XIOS has active at a time step: those of the enabled output files whose sampling time it is (diagnostic_to_be_sampled /
// field_is_active).
static std::vector<DiagnosticFile> diag_files;
static std::set<std::string> diags_in_files;  // what those files need, at any step

bool AtmPhysics::sampled(const std::string& id) const {
  if (!diags_in_files.count(id)) return false;
  if (optional_site_) optional_site_->asked = true;
  const double t = double(model_.timestep) * model_.settings.dt;
  for (const auto& f : diag_files)
    for (const auto& d : f.fields)
      if (d.needs(id) && d.at(t, model_.settings.dt)) return true;
  return false;
}

AtmPhysics::AtmPhysics(Model& model, const std::string& config_path) : model_(model), nml_(config_path) {
  diag_files = read_diagnostic_files(config_path, model.config.io, model.settings.dt);
  diags_in_files.clear();
  for (const DiagnosticFile& f : diag_files)
    for (const RequestedDiagnostic& d : f.fields) diags_in_files.insert(d.sent.begin(), d.sent.end());
  writes_diagnostics_ = nml_.get_logical("io", "write_diag", false) && nml_.get_logical("io", "use_xios_io", false);
  const auto w3 = model.fs(lfric::FsKind::W3);
  store.ncells = w3->ncell();
  store.nowned = w3->mesh().last_edge_cell();
  store.nhalo1 = w3->mesh().halo_depth() >= 1 ? w3->mesh().last_halo_cell(1) : store.nowned;
  store.nlayers = w3->nlayers();
  store.get_space = [&model](lfric::FsKind k, bool twod) {
    return twod ? model.spaces.get_fs(model.meshes.twod, model.k_h, model.k_v, k) : model.fs(k);
  };
  store.config = &nml_;
  // the number of surface tiles selects the layouts recorded for it
  lfric::physics::jules_control_init_mod::init(nml_);
  store.nst = lfric::physics::jules_control_init_mod::n_surf_tile;
  store.rad = sections().rad;
  // um_domain_init: the physics' eta_theta_levels are the mesh's eta
  lfric::physics::level_heights_mod::set_from_mesh(model.fs(lfric::FsKind::W3)->mesh().eta());
  store.axis_size = [this](const std::string& axis) {
    for (const auto& [n, size] : multidata_axis_dimensions())
      if (n == axis) return size;
    return 0;
  };
  // the fields create_physics_prognostics_mod allocates only in some configurations
  store.allocated = [this](const std::string& n) -> int {
    const bool casim = nml_.get_logical("microphysics", "microphysics_casim", false);
    if (n == "precfrac") return nml_.get_logical("microphysics", "l_mcr_precfrac", false);
    if (n == "nl_mphys" || n == "nr_mphys" || n == "ni_mphys" || n == "ns_mphys" || n == "ng_mphys") return casim;
    const bool comorph = nml_.get_string("convection", "cv_scheme", "gregory_rowntree") == "comorph";
    if (n == "conv_ppn_frac" || n == "pressure_inc_env") return comorph;  // (l_pc2_homog_conv_pressure follows cv_scheme with pc2)
    if (n == "conv_prog_dtheta") return nml_.get_logical("convection", "l_conv_prog_dtheta", false);
    if (n == "shear" || n == "visc_h" || n == "visc_m") return nml_.get_logical("mixing", "smagorinsky", false);
    if (n == "conv_prog_dmv") return nml_.get_logical("convection", "l_conv_prog_dq", false);
    if (n == "murk") return nml_.get_logical("aerosol", "murk", false);
    // the screen-level temperature, humidity and cloud water jules_imp_alg makes for the bl_extra diagnostics
    // (initialise_diags_for_jules_imp: the fields the thermal speed, gusts, visibility, fog and dew point diagnostics need;
    // here when a diagnostic file lists one of them)
    {
      static const std::map<std::string, std::vector<std::string>> screen = {
          {"", {"turbulence__thermal_speed", "surface__ustar_implicit", "surface__wind_gust", "surface__scale_dep_wind_gust",
                "surface__visibility_no_precip", "surface__visibility_with_precip", "surface__fog_fraction", "surface__vis_prob_5km",
                "surface__dew_point"}},
          {"_ssi", {"surface__visibility_with_precip_ssi", "surface__fog_fraction_ssi", "surface__dew_point_ssi"}},
          {"_land", {"surface__visibility_with_precip_land", "surface__fog_fraction_land", "surface__dew_point_land"}}};
      // (the relative humidity: only when a file takes it)
      if (n == "rh1p5m" || n == "rh1p5m_ssi" || n == "rh1p5m_land") {
        if (!(nml_.get_logical("io", "write_diag", false) && nml_.get_logical("io", "use_xios_io", false))) return 0;
        for (const auto& f : diag_files)
          for (const auto& fid : f.fields)
            if (fid.needs("surface__" + n)) return 1;
        return 0;
      }
      for (const char* base : {"t1p5m", "q1p5m", "qcl1p5m"})
        for (const auto& [suffix, ids] : screen)
          if (n == std::string(base) + suffix) {
            if (!(nml_.get_logical("io", "write_diag", false) && nml_.get_logical("io", "use_xios_io", false))) return 0;
            // (or the fields themselves; the three are made together)
            for (const char* own : {"surface__t1p5m", "surface__q1p5m", "surface__qcl1p5m"})
              for (const auto& f : diag_files)
                for (const auto& fid : f.fields)
                  if (fid.needs(own + suffix)) return 1;
            for (const auto& f : diag_files)
              for (const auto& fid : f.fields)
                for (const auto& id : ids)
                  if (fid.needs(id)) return 1;
            return 0;
          }
    }
    // the UKCA chemistry and GLOMAP-mode fields
    const std::string chem = nml_.get_string("chemistry", "chem_scheme", "none");
    const bool ukca_chem = chem == "offline_ox" || chem == "strattrop" || chem == "strat_test";
    const bool glomap_ukca = nml_.get_string("section_choice", "aerosol", "none") == "um" &&
                             nml_.get_string("aerosol", "glomap_mode", "climatology") == "ukca";
    // StratTrop: the 80 tracers and, with GLOMAP-mode aerosol, the 12 emission fields are allocated (create_physics_prognostics_mod
    // 1224-1280, 1520-1580: not empty), where the BOMEX layouts hold them empty
    if (chem == "strattrop" || chem == "strat_test") {
      if (strattrop_tracers().count(n)) return 1;
      if (strattrop_emissions().count(n)) return nml_.get_string("section_choice", "aerosol", "none") == "um";
    }
    // The gases the radiation can read from the chemistry fields (create_physics_prognostics: allocated with an 'ancil' or
    // 'prognostic' gas, else empty; the chemistry schemes above are checked first)
    static const std::set<std::string> rad_gases = {"ch4", "co", "co2", "h2o", "hcn", "n2o", "nh3", "he", "n2", "o2", "cs", "k", "li",
                                                    "na", "rb", "tio", "vo", "h2", "so2"};
    if (rad_gases.count(n)) {
      const std::string opt = nml_.get_string("radiative_gases", n + "_rad_opt", "off");
      if (opt == "ancil" || opt == "prognostic") return 1;
    }
    // (l_albedo_obs: the observed albedos and their scaling; empty otherwise)
    if (n == "albedo_obs_vis" || n == "albedo_obs_nir" || n == "albedo_obs_scaling")
      return nml_.get_logical("jules_radiation", "l_albedo_obs", false);
    // (EasyAerosol: the climatologies the radiation reads as an extra aerosol mode)
    if (n == "easy_absorption_sw" || n == "easy_extinction_sw" || n == "easy_asymmetry_sw")
      return nml_.get_logical("aerosol", "easyaerosol_sw", false);
    if (n == "easy_absorption_lw" || n == "easy_extinction_lw" || n == "easy_asymmetry_lw")
      return nml_.get_logical("aerosol", "easyaerosol_lw", false);
    if (n == "o3") return ukca_chem || nml_.get_string("radiative_gases", "o3_rad_opt", "off") == "prognostic";
    if (n == "h2o2" || n == "no3" || n == "oh" || n == "ho2") return ukca_chem;
    if (n == "so2") {
      const std::string so2 = nml_.get_string("radiative_gases", "so2_rad_opt", "off");
      return glomap_ukca || so2 == "ancil" || so2 == "prognostic";
    }
    static const std::set<std::string> glomap_fields = {
        "dms", "h2so4", "dmso", "monoterpene", "secondary_organic", "h2o2_limit", "n_nuc_sol", "nuc_sol_su",
        "nuc_sol_om", "dms_conc_ocean", "surf_wetness", "emiss_bc_biofuel", "emiss_bc_biomass",
        "emiss_bc_biomass_high", "emiss_bc_biomass_low", "emiss_bc_fossil", "emiss_dms_land", "emiss_monoterp",
        "emiss_om_biofuel", "emiss_om_biomass", "emiss_om_biomass_high", "emiss_om_biomass_low", "emiss_om_fossil",
        "emiss_so2_high", "emiss_so2_low", "emiss_so2_nat"};
    if (glomap_fields.count(n)) return glomap_ukca;
    return -1;
  };
}

atm::Fld& AtmPhysics::fresh(const std::string& name) { return store.create_like(name, store[name]); }
// CASIM's mechanistic (Abdul-Razzak and Ghan) droplet activation: casim_iopt_act > fixed_number
bool AtmPhysics::casim_arg_activation() const {
  return nml_.get_logical("microphysics", "microphysics_casim", false) &&
         nml_.get_string("microphysics", "casim_activation", "fixed") == "arg";
}
atm::Fld& AtmPhysics::fresh_like(const std::string& name, const std::string& like) {
  return store.create_like(name, store[like]);
}
// Port of get_multidata_field_dimension (multidata_field_dimensions_mod) for the items lfric_atm's
// sync_multidata_field_dimensions sets. Left out, so XIOS keeps the XML's size and names the axis if a file
// needs it: nudging_levels (nudging), whose size comes from
// code not ported. sync_time_dimensions sets nothing: its four axes are sized only from ancillary or LBC files,
// which the port does not read.
void AtmPhysics::basic_initialisations(const lfric::NamelistFile& nml, const int ncells) {
  lfric::physics::jules_control_init_mod::init(nml);
  if (nml.get_string("section_choice", "radiation", "none") == "socrates") lfric::physics::socrates_setup::init(nml, ncells);
}

std::vector<std::pair<std::string, int>> AtmPhysics::multidata_axis_dimensions(const lfric::NamelistFile& nml_, const int nlayers) {
  namespace jci = lfric::physics::jules_control_init_mod;
  namespace soc = lfric::physics::socrates_init_mod;
  namespace upi = lfric::physics::um_physics_init_mod;
  const int n_land_tile = jci::n_land_tile, n_surf_tile = jci::n_surf_tile;
  const int number_of_layers = nlayers;
  const bool rad_none = nml_.get_string("section_choice", "radiation", "none") == "none";
  const int n_sw_band = soc::n_sw_band, n_lw_band = soc::n_lw_band;
  const auto rad = [rad_none](int dim) { return rad_none ? 1 : dim; };
  constexpr int sm_levels = 4, nsmax = 3;  // jules_control_init_mod, jules_physics_init_mod
  constexpr int n_surf_interp = 11;        // jules_control_init_mod
  constexpr int ndiv = 6;                  // dust_parameters_mod: LFRic always sets l_twobin_dust false
  const int rad_nband = nml_.get_logical("jules_radiation", "l_spec_albedo", false) ? 2 : 1;  // check_jules_radiation
  const bool horizon = !rad_none && nml_.get_string("radiation", "topography", "flat") == "horizon";
  // (horizon_angles and horizon_aspects: n_horiz_layer * n_horiz_ang and n_horiz_ang with topography 'horizon', else 1)
  const int n_horiz_ang = horizon ? nml_.get_int("radiation", "n_horiz_ang") : 1;
  const int n_horiz_angles = horizon ? nml_.get_int("radiation", "n_horiz_layer") * n_horiz_ang : 1;
  // photol_species: n_phot_spc with StratTrop, the number of photolysis reactions ukca_get_photol_reaction_data returns (set
  // by um_ukca_init, which the port runs lazily and does not yet run for StratTrop: the Fortran case's log, i_ukca_chem_version 117,
  // has 60 FJX_JFACTA lines); else 1
  const int n_phot_spc = nml_.get_string("chemistry", "chem_scheme", "none") == "strattrop" ? 60 : 1;
  // aod_wavel: npd_ukca_aod_wavel with l_radaer (multidata_field_dimensions_mod), else 1
  const bool l_radaer_dims = nml_.get_logical("aerosol", "l_radaer", false);
  std::vector<std::pair<std::string, int>> dims = {
      {"plant_func_types", lfric::physics::jules_surface_types_mod::npft},
      {"sea_ice_categories", jci::n_sea_ice_tile},
      {"land_tiles", n_land_tile},
      {"surface_tiles", n_surf_tile},
      {"surface_regrid_vars", n_surf_interp},
      {"snow_layers_and_tiles", nsmax * n_land_tile},
      {"soil_levels", sm_levels},
      {"soil_levels_and_tiles", sm_levels * n_land_tile},
      {"land_tile_rad_band", n_land_tile * rad_nband},
      {"monthly_climatology", 12},
      {"boundary_layer_types", 7},
      {"entrainment_levels", 3},
      {"dust_divisions", ndiv},
      {"radiation_levels", number_of_layers + 1},
      {"aero_modes", upi::mode_dimen},
      {"sw_bands_aero_modes", rad(upi::sw_band_mode)},
      {"lw_bands_aero_modes", rad(upi::lw_band_mode)},
      {"horizon_angles", n_horiz_angles},
      {"horizon_aspects", n_horiz_ang},
      {"aod_wavel", l_radaer_dims ? 6 : 1},  // npd_ukca_aod_wavel
      {"sw_bands", rad(n_sw_band)},
      {"lw_bands", rad(n_lw_band)},
      {"sw_bands_surface_tiles", rad(n_sw_band * n_surf_tile)},
      {"lw_bands_surface_tiles", rad(n_lw_band * n_surf_tile)},
      {"sw_bands_radiation_levels", rad(n_sw_band * (number_of_layers + 1))},
      {"lw_bands_radiation_levels", rad(n_lw_band * (number_of_layers + 1))},
      {"photolysis_pathways", rad(soc::n_pathway)},
      {"random_seed_size", 8},  // gfortran's random_seed(size=): 8 default integers
      {"photol_species", n_phot_spc},
  };
  if (nml_.get_string("section_choice", "stochastic_physics", "none") == "um") {
    // stph_spectral_dim: the number of (n, m) pairs of the spectral pattern up to stph_n_max, without (0, 0)
    const int nmax = nml_.get_int("stochastic_physics", "stph_n_max");
    dims.push_back({"stph_spectral_dimensions", (nmax + 1) * (nmax + 2) / 2 - 1});
  }
  if (nml_.get_logical("cosp", "l_cosp", false)) {
    // cosp_mod's sizes: 7 ISCCP optical depth bins and 7 pressure bins, 40 CloudSat levels, 15 backscatter bins
    // (left out without COSP: no file of such a run outputs a COSP field)
    dims.push_back({"cloud_subcols", nml_.get_int("cosp", "n_subcol_gen")});
    dims.push_back({"isccp_ctp_tau_bins", 7 * 7});
    dims.push_back({"cloudsat_levels", 40});
    dims.push_back({"csat_lvls_atb_bins", 40 * 15});
  }
  return dims;
}

// The zoom axes of sync_multidata_field_dimensions (tile numbers are 1-based in the namelist, XIOS begins at 0).
std::vector<AtmPhysics::ZoomAxis> AtmPhysics::multidata_zoom_axes(const lfric::NamelistFile& nml_) {
  namespace jci = lfric::physics::jules_control_init_mod;
  constexpr int imdi = -32768;
  const char* g = "jules_surface_types";
  const auto tile = [&](const char* k) { return nml_.raw(g, k) ? nml_.get_int(g, k) : imdi; };
  const bool urban2t = nml_.get_logical("jules_surface", "l_urban2t", false);
  return {
      {"surface_tiles_sea_zoom_axis", jci::n_land_tile, 1},
      {"surface_tiles_sea_ice_zoom_axis", jci::n_land_tile + 1, jci::n_sea_ice_tile},
      {"surface_tiles_c3_grass_zoom_axis", tile("c3_grass") - 1, 1},
      {"surface_tiles_land_ice_zoom_axis", tile("ice") - 1, 1},
      {"surface_tiles_urban_zoom_axis", (urban2t ? tile("urban_canyon") : tile("urban")) - 1, 1},
  };
}

AtmPhysics::Sections AtmPhysics::sections() const {
  Sections s;
  const auto sec = [&](const char* k) { return nml_.get_string("section_choice", k, "none"); };
  s.mphys = sec("microphysics") == "um";
  s.rad = sec("radiation") == "socrates";
  s.bl = sec("boundary_layer") == "um";
  s.jules = sec("surface") == "jules";
  s.cloud_um = sec("cloud") == "um";
  s.pc2 = s.cloud_um && nml_.get_string("cloud", "scheme") == "pc2";
  s.conv_um = sec("convection") == "um";
  if (s.conv_um) s.cv_scheme = nml_.get_string("convection", "cv_scheme");
  return s;
}
// update_tile_temperature_alg (gungho_driver's step): the sea tile's temperature from the time-interpolated list of
// specified sea surface temperatures, at the model time of the step.
void AtmPhysics::update_tile_temperature() {
  const auto fn = nml_.raw("specified_surface", "function_name_sst");
  if (!fn || nml_.get_string("specified_surface", "function_name_sst") != "time_interpolated") return;
  double t = double(model_.timestep) * model_.settings.dt;
  const std::string units = nml_.get_string("specified_surface", "time_units_sst");
  if (units == "minutes") t = t / 60;
  else if (units == "hours") t = t / 3600;
  else if (units == "days") t = t / 86400;
  else if (units != "seconds") throw std::runtime_error("atm physics: unknown time_units_sst");
  const std::vector<double> times = nml_.get_real_list("specified_surface", "time_data_sst");
  std::vector<double> temps = nml_.get_real_list("specified_surface", "sea_surf_temps");
  // (only profile_size_sst values of the profile are used)
  if (nml_.raw("specified_surface", "profile_size_sst")) {
    const std::size_t np = std::size_t(nml_.get_int("specified_surface", "profile_size_sst"));
    if (temps.size() > np && times.size() == np) temps.resize(np);
  }
  const int n = int(times.size());
  double now = 0.0;
  if (int(temps.size()) != n) throw std::runtime_error("atm physics: prof_vary not same size as times");
  if (n == 1) now = temps[0];
  else if (t <= times[0]) now = temps[0];
  else if (t >= times[n - 1]) now = temps[n - 1];
  else
    for (int i = 0; i < n - 1; ++i)
      if (times[i + 1] > t) {
        const double tau = (t - times[i]) / (times[i + 1] - times[i]);
        now = (1 - tau) * temps[i] + tau * temps[i + 1];
        break;
      }
  // multi_insert_kernel at first_sea_tile
  atm::Fld& tt = store["tile_temperature"];
  const int first_sea_tile = lfric::physics::jules_control_init_mod::first_sea_tile;
  for (int c = 0; c < store.ncells; ++c) tt.r[std::size_t(tt.fs->dofmap_host(c, 0)) * tt.ndata + first_sea_tile - 1] = now;
}

void AtmPhysics::planet_constants_mod_init() { lfric::physics::planet_constants_mod::init(nml_); }

namespace {

// calc_dz_face_code over every cell: dz at the dofs 1..df_to_do of dz's space.
void calc_dz_face(atm::Fld& dz, const atm::Fld& height, const atm::Fld& height_face, int df_to_do, bool include_surface,
                  int ncells, int nlayers) {
  for (int c = 0; c < ncells; ++c)
    for (int df = 0; df < df_to_do; ++df) {
      const int mdz = dz.fs->dofmap_host(c, df), mh = height.fs->dofmap_host(c, df);
      dz.r[mdz] = height.r[mh] - height_face.r[mdz];
      for (int k = 1; k <= nlayers - 1; ++k) dz.r[mdz + k] = height.r[mh + k] - height.r[mh + k - 1];
      if (include_surface) dz.r[mdz + 1] = dz.r[mdz + 1] + dz.r[mdz];
      dz.r[mdz + nlayers] = 2.0 * (height_face.r[mdz + nlayers] - height.r[mh + nlayers - 1]);
    }
}

// calc_dz_centre_code
void calc_dz_centre(atm::Fld& dz, const atm::Fld& height, int df_to_do, int ncells, int nlayers) {
  for (int c = 0; c < ncells; ++c)
    for (int df = 0; df < df_to_do; ++df) {
      const int mdz = dz.fs->dofmap_host(c, df), mh = height.fs->dofmap_host(c, df);
      for (int k = 0; k < nlayers; ++k) dz.r[mdz + k] = height.r[mh + k + 1] - height.r[mh + k];
    }
}

// get_height_fv on a continuous space (W1, W2): the cells' contributions chi_3 * basis / multiplicity, summed in
// cell order as height_continuous_code does (planar). The chi coordinate space is Wtheta (two dofs, the bottom
// and the top of each layer); the basis weights of its two dofs at each dof of the height space follow.
void height_continuous(atm::Fld& height, const lfric::Field& chi3, int ncells, int nlayers) {
  const lfric::FunctionSpace& cfs = chi3.fs();
  const auto chi = chi3.data();
  const int ndf = height.ndf;
  std::vector<std::array<double, 2>> basis(ndf);
  for (int df = 0; df < ndf; ++df) {
    if (ndf == 6) basis[df] = df < 4 ? std::array<double, 2>{0.5, 0.5} : df == 4 ? std::array<double, 2>{1.0, 0.0} : std::array<double, 2>{0.0, 1.0};
    else if (ndf == 12) basis[df] = df < 4 ? std::array<double, 2>{1.0, 0.0} : df < 8 ? std::array<double, 2>{0.5, 0.5} : std::array<double, 2>{0.0, 1.0};
    else throw std::runtime_error("atm physics: height_continuous: unexpected space");
  }
  std::vector<double> mult(height.r.size(), 0.0), rm(height.r.size());
  for (int c = 0; c < ncells; ++c)
    for (int k = 0; k < nlayers; ++k)
      for (int df = 0; df < ndf; ++df) mult[height.fs->dofmap_host(c, df) + k] += 1.0;
  for (std::size_t i = 0; i < mult.size(); ++i) rm[i] = 1.0 / mult[i];
  std::fill(height.r.begin(), height.r.end(), 0.0);
  for (int c = 0; c < ncells; ++c)
    for (int df = 0; df < ndf; ++df) {
      const int hb = height.fs->dofmap_host(c, df);
      for (int dc = 0; dc < 2; ++dc) {
        // chi's dofs are the nodes of a horizontal order-2 grid at the bottom and top of a layer; on a flat
        // surface all of them hold the same height, so the weights fall on the node under the dof: its bottom
        // (dof 0) and its top (the dof whose stack continues dof 0's)
        int top = 1;
        while (cfs.dofmap_host(c, top) != cfs.dofmap_host(c, 0) + 1) ++top;
        const int cb = cfs.dofmap_host(c, dc == 0 ? 0 : top);
        for (int k = 0; k < nlayers; ++k) height.r[hb + k] = height.r[hb + k] + rm[hb + k] * chi(cb + k) * basis[df][dc];
      }
    }
}

}  // namespace

// The constants the physics algorithms fetch from sci_geometric_constants_mod and physics_constants_mod.
void AtmPhysics::geometry() {
  using lfric::FsKind;
  Model& m = model_;
  const int nc = store.ncells, nl = store.nlayers;
  const std::pair<const char*, FsKind> heights[] = {{"height_w1", FsKind::W1}, {"height_w2", FsKind::W2},
                                                    {"height_w3", FsKind::W3}, {"height_wth", FsKind::Wtheta}};
  for (const auto& [name, kind] : heights) {
    if (!store.has(name)) store.create_like(name, store["theta"]);  // (not captured: shape irrelevant)
    if (kind == FsKind::W1 || kind == FsKind::W2)
      atm::import_field(store[name], compute_height_continuous(m, kind), nc);
    else
      atm::import_field(store[name], compute_height(m, kind), nc);
  }
  atm::Fld& hw1 = store["height_w1"];
  atm::Fld& hw2 = store["height_w2"];
  atm::Fld& hw3 = store["height_w3"];
  atm::Fld& hwt = store["height_wth"];

  // get_dz_at_wtheta
  atm::Fld& dz_wth = store["dz_wth"];
  calc_dz_face(dz_wth, hw3, hwt, 1, false, nc, nl);

  // get_delta_at_wtheta: dx_at_w2 = detj_at_w2 / dA_at_w2, then the smallest dx of the four faces
  {
    const lfric::Field detj = get_detj_at_w2(m);
    const lfric::Field da = m.physics->da_at_w2;
    atm::Fld dx = store.create_like("dx_at_w2", store["height_w2"]);
    atm::Fld tmp = dx;
    atm::import_field(dx, detj, nc);
    atm::import_field(tmp, da, nc);
    atm::X_divideby_Y(dx, dx, tmp);
    atm::Fld& delta = store["delta"];
    const double large = std::numeric_limits<double>::max();
    for (int c = 0; c < nc; ++c) {
      const int mw = delta.fs->dofmap_host(c, 0), mw2 = delta.fs->dofmap_host(c, 1);
      delta.r[mw] = large;
      for (int k = 0; k < nl; ++k) {
        double mindx = large;
        for (int df = 0; df < 4; ++df) mindx = lfric::physics::fmin2(mindx, dx.r[dx.fs->dofmap_host(c, df) + k]);
        delta.r[mw2 + k] = mindx;
        delta.r[mw + k] = lfric::physics::fmin2(mindx, delta.r[mw + k]);
      }
    }
    store.erase("dx_at_w2");
    // um_domain_init: delta_lambda = sum_X(delta) / (sum_X(ones) planet_radius) (set here when the mesh is not planar,
    // where the physics cannot read the mesh name)
    if (m.meshes.prime->is_spherical()) {
      // (sum_X: the owned dofs, then the sum over the ranks)
      double sum_delta = 0.0, sum_ones = 0.0;
      for (int k = 0; k < delta.fs->last_dof_owned(); ++k) {
        sum_delta += delta.r[std::size_t(k)];
        sum_ones += 1.0;
      }
      sum_delta = lfric::parallel::global_sum(sum_delta);
      sum_ones = lfric::parallel::global_sum(sum_ones);
      lfric::physics::cderived_mod::delta_lambda = sum_delta / (sum_ones * nml_.get_real("extrusion", "planet_radius"));
      lfric::physics::cderived_mod::delta_phi = lfric::physics::cderived_mod::delta_lambda;
    }
  }

  // create_mixing_geometries
  const double dt = m.settings.dt;
  const double radius = nml_.get_real("extrusion", "planet_radius");
  {
    // rdz_w3 = 1 / dz_centre(height_wth)
    atm::Fld& rdz_w3 = store["rdz_w3"];
    calc_dz_centre(rdz_w3, hwt, 1, nc, nl);
    for (double& x : rdz_w3.r) x = lfric::physics::fipow(x, -1);
    // dtrdz_wth = dt / (dz_face(height_w3, height_wth, including the surface layer) * (R + height_wth)^2)
    atm::Fld& dtrdz = store["dtrdz_wth"];
    calc_dz_face(dtrdz, hw3, hwt, 1, true, nc, nl);
    for (std::size_t k = 0; k < dtrdz.r.size(); ++k) {
      const double r2 = lfric::physics::fipow(radius + hwt.r[k], 2);
      dtrdz.r[k] = dtrdz.r[k] * r2;
      dtrdz.r[k] = dt / dtrdz.r[k];
    }
    // rdz_fd1 (on W1) = 1 / dz_face(height_w2, height_w1) at the four horizontal-edge dofs
    atm::Fld& fd1 = store["rdz_fd1"];
    atm::setval_X(fd1, fd1);  // (keeps the layout)
    std::fill(fd1.r.begin(), fd1.r.end(), 1.0);
    calc_dz_face(fd1, hw2, hw1, 4, false, nc, nl);
    for (double& x : fd1.r) x = lfric::physics::fipow(x, -1);
    // max_diff_smag = (0.125 max_diff_factor / dt) delta^2
    atm::Fld& md = store["max_diff_smag"];
    const double factor = nml_.raw("mixing", "max_diff_factor") ? nml_.get_real("mixing", "max_diff_factor") : -32768.0 * 32768.0;
    const double diffusion_const = 0.125 * factor / dt;
    atm::setval_X(md, store["delta"]);
    for (double& x : md.r) x = lfric::physics::fipow(x, 2);
    atm::inc_a_times_X(diffusion_const, md);
  }

  // dtrdz_fd2 (on W2) = dt / (dz_centre(height_w1) (R + height_w2)^2) at the four horizontal-face dofs, and the latitude
  {
    atm::Fld& d = store.create_like("dtrdz_fd2", store["height_w2"]);
    std::fill(d.r.begin(), d.r.end(), 1.0);
    for (int c = 0; c < nc; ++c)
      for (int df = 0; df < 4; ++df) {
        const int mdz = d.fs->dofmap_host(c, df), mh = hw1.fs->dofmap_host(c, df);
        for (int k = 0; k < nl; ++k) d.r[mdz + k] = hw1.r[mh + k + 1] - hw1.r[mh + k];
      }
    for (std::size_t k = 0; k < d.r.size(); ++k) {
      const double r2 = lfric::physics::fipow(radius + hw2.r[k], 2);
      d.r[k] = d.r[k] * r2;
      d.r[k] = dt / d.r[k];
    }
    if (store.has("latitude") || store.has("longitude")) {
      if (!m.meshes.prime->is_spherical()) {
        if (store.has("latitude")) std::fill(store["latitude"].r.begin(), store["latitude"].r.end(), m.settings.f_lat);
        if (store.has("longitude")) std::fill(store["longitude"].r.begin(), store["longitude"].r.end(), m.settings.f_lon);
      } else {
        // compute_latlon_code on the sphere: the prime mesh's chi in the bottom layer, evaluated at the W3 node (so the
        // mean of the layer's bottom and top, the height half way up the first layer), then chi2llr
        if (m.coordinates.transform.xyz || m.coordinates.transform.to_stretch)
          throw std::runtime_error("atm physics: latitude is ported for native spherical coordinates only");
        const lfric::Coordinates& cc = m.coordinates;
        for (const lfric::Field& g : cc.chi) lfric::ops::exchange_if_dirty(g);
        lfric::ops::exchange_if_dirty(cc.panel_id);
        const auto host = [](const lfric::Field& g) {
          const auto mm = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), g.data());
          return std::vector<double>(mm.data(), mm.data() + mm.extent(0));
        };
        const std::vector<double> chi1 = host(cc.chi[0]), chi2 = host(cc.chi[1]), chi3 = host(cc.chi[2]),
                                  pid = host(cc.panel_id);
        const lfric::FunctionSpace& wx = cc.chi[0].fs();
        const auto fs2d = m.spaces.get_fs(m.meshes.twod, 0, 0, FsKind::W3);
        std::vector<std::array<double, 3>> centre = {fs2d->nodal_coords(0)};
        const auto basis = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), wx.basis_at(centre, false));
        for (int c = 0; c < nc; ++c) {
          double a = 0.0, b = 0.0, h = 0.0;
          for (int df = 0; df < wx.ndf(); ++df) {
            a = a + chi1[wx.dofmap_host(c, df)] * basis(0, df, 0);
            b = b + chi2[wx.dofmap_host(c, df)] * basis(0, df, 0);
            h = h + chi3[wx.dofmap_host(c, df)] * basis(0, df, 0);
          }
          const int ipanel = static_cast<int>(pid[cc.panel_id.fs().dofmap_host(c, 0)]);
          double lon, lat, r;
          lfric::kernels::chi2llr(cc.transform, a, b, h, ipanel, lon, lat, r);
          if (store.has("latitude")) { atm::Fld& f = store["latitude"]; f.r[f.fs->dofmap_host(c, 0)] = lat; }
          if (store.has("longitude")) { atm::Fld& f = store["longitude"]; f.r[f.fs->dofmap_host(c, 0)] = lon; }
        }
      }
    }
  }

  // The area of the W2 faces and one over the number of cells sharing each
  {
    for (const char* n : {"dA", "da"})
      if (store.has(n)) atm::import_field(store[n], m.physics->da_at_w2, nc);
    atm::import_field(store["w2_rmultiplicity"], w2_rmultiplicity_fv(m), nc);
  }

  // face selectors (compute_face_selector over the 2D mesh)
  {
    auto w2h = m.spaces.get_fs(m.meshes.twod, m.k_h, m.k_v, FsKind::W2H);
    std::vector<int> counter(w2h->undf(), 0);
    atm::Fld& ew = store["face_selector_ew"];
    atm::Fld& ns = store["face_selector_ns"];
    std::fill(ew.i.begin(), ew.i.end(), 0);
    std::fill(ns.i.begin(), ns.i.end(), 0);
    for (int c = 0; c < nc; ++c) {
      const int idx = ew.fs->dofmap_host(c, 0);
      const int fw = w2h->dofmap_host(c, 0), fs_ = w2h->dofmap_host(c, 1), fe = w2h->dofmap_host(c, 2), fn = w2h->dofmap_host(c, 3);
      const int w_val = counter[fw], s_val = counter[fs_], e_val = counter[fe], n_val = counter[fn];
      if (ew.i[idx] == 0) {
        if (w_val == 0 && e_val == 0) { ew.i[idx] = 2; counter[fw] = 1; counter[fe] = 1; }
        else if (w_val == 0 && e_val == 1) { ew.i[idx] = 1; counter[fw] = 1; }
        else if (w_val == 1 && e_val == 0) { ew.i[idx] = -1; counter[fe] = 1; }
      }
      if (ns.i[idx] == 0) {
        if (s_val == 0 && n_val == 0) { ns.i[idx] = 2; counter[fs_] = 1; counter[fn] = 1; }
        else if (s_val == 0 && n_val == 1) { ns.i[idx] = 1; counter[fs_] = 1; }
        else if (s_val == 1 && n_val == 0) { ns.i[idx] = -1; counter[fn] = 1; }
      }
    }
  }
}

void AtmPhysics::initialise() {
  using atm::Store;
  random_parameters_module_init(nml_);
  // (RADAER's mode axes of the radiation fields need the spectral files' band counts and n_radaer_mode)
  if (sections().rad && nml_.get_logical("aerosol", "l_radaer", false)) lfric::physics::socrates_setup::init(nml_, store.ncells);
  for (const auto& l : layout_table) {
    // (fields in the spaces the port lacks, such as W1 and the finite-difference ones, are not created:
    // a kernel call that needs one stops with a message)
    try {
      store.create(l.field);
    } catch (const std::runtime_error& e) {
      if (std::string(e.what()).find("not ported") == std::string::npos) throw;
    }
  }

  // the aerosol mesh's fields (coarse_rad_aerosol). The fields of the same names in `store` stay at their start values: the convection and
  // UKCA kernels are passed them, but read only the dust, which is on the prime mesh.
  if (model_.aerosol_level) coarse_aerosol_ = std::make_shared<CoarseAerosol>(model_, store);

  // radiation increments (no kernel passes them, so no layout was recorded)
  if (sections().rad)
    for (const char* n : {"dtheta_rad", "dmv_pc2_rad"})
      if (!store.has(n)) store.create_like(n, store["theta"]);

  // the murk emission (murk_prognostic): a Wtheta field like murk, filled from the ancillary (no kernel passes it, so no layout)
  if (nml_.get_logical("aerosol", "murk_prognostic", false) && store.has("murk") && !store.has("murk_source"))
    store.create_like("murk_source", store["murk"]);

  // the internal flux of surf_temp_forcing 'int_flux' (no recorded kernel call passes it either)
  if (nml_.get_string("specified_surface", "surf_temp_forcing", "none") == "int_flux" && !store.has("internal_flux"))
    store.create_2d("internal_flux", 1);

  // init_*_fields_alg: the constants, then the kernels.
  for (const auto& s : init_table) {
    if (!store.has(s.field)) continue;
    if (!init_condition(s.cond, nml_)) continue;
    if (coarse_aerosol_ && coarse_aerosol_->holds(s.field)) Store::setval(coarse_aerosol_->store[s.field], init_value(s.value, nml_));
    atm::Fld& f = store[s.field];
    if (s.is_int)
      Store::setval(f, std::int32_t(std::atoi(s.value)));
    else
      Store::setval(f, init_value(s.value, nml_));
  }
  if (sections().rad) lfric::physics::socrates_setup::init(nml_, store.ncells);
  if (sections().rad) {
    // gungho_model_mod's gas_calc_all at start-up
    const double t0 = gas_start_offset(nml_);
    lfric::physics::socrates_setup::model_seconds_override() = t0;
    lfric::physics::socrates_setup::gas_now(nml_, t0);
  }
  if (sections().cloud_um) store.call("initial_cloud");
  // process_urban_alg (gungho_init_fields): the canyon roughness, displacement and emissivity from the urban geometry
  if (sections().jules && nml_.get_logical("jules_surface", "l_urban2t", false)) store.call("process_urban.1");
  store.call("initial_surface");
  store.call("initial_soil");
  // (init_soil_fields_alg: with an analytic start or ancil_option 'none' only. With ancillaries read from file process_soil runs from
  // process_inputs, after the soil fields are filled; with ancil_option 'start_dump' it does not run)
  if (!model_.settings.ancil.on && !model_.settings.ancil.from_start_dump) store.call("process_soil.1");
  store.call("initial_snow");
  geometry();
  // (gungho_model_mod calls illuminate_alg once at start-up for socrates: it only saves the date)
  if (sections().rad) illuminate_alg();
  // init_fd_prognostics_dump: the dump's zh, cloud fractions, z0msea and dust replace the defaults above
  // (a restart takes everything from the checkpoint: gungho_init_fields reads no dump, and with ancil_option 'fixed' no ancillary file
  // for checkpoint_read. With 'updating' it still sets up the time axes and populates the time-varying ancillaries over the checkpoint
  // (ancil::init_physics_fields skips the static reads and process_inputs_alg).)
  const bool restart = starts_from_checkpoint(model_);
  // the &aerosol configuration (glomap_mode of the dust emission in jules_exp) is loaded with the namelist, not on first use
  lfric::physics::aerosol_config_mod::init(nml_);
  if (model_.settings.start_dump.on && !restart) start_dump_physics_fields(model_, store);
  // ancil_option 'fixed': the rest of the dump, the ancillary files, and process_inputs_alg
  // (a restart with updating ancillaries does this after the checkpoint is read: restart_ancillaries)
  if (model_.settings.ancil.on && !restart)
    ancil_updater_ = ancil::init_physics_fields(model_, store, nml_, [&]() { store.call("process_soil.1"); }, coarse_aerosol_.get());
  // ancil_option 'idealised': read_state of the gases and the internal flux (init_ancils' create_fd_ancils_idealised)
  if (model_.settings.ancil.idealised && !restart) ancil::read_idealised_fields(model_, store, nml_);
  // gungho_init_fields: the random seed and the power laws of stochastic physics
  if (nml_.get_string("section_choice", "stochastic_physics", "none") == "um") stochastic_physics_init();
}

// gungho_init_fields on a restart with ancil_option 'updating': after read_checkpoint, init_variable_fields sets the time axes up and
// populates the time-varying ancillary fields at the restart date over the checkpoint's values (the static ones and process_inputs_alg
// are skipped). With init_option 'checkpoint_dump' it is a new run: the time-varying ancillaries of ancil_option 'fixed' or 'updating'
// replace the checkpoint's values, and process_inputs_alg puts the sea ice, the sea surface temperature and the snow analysis in.
void AtmPhysics::restart_ancillaries() {
  if (!model_.settings.ancil.on) return;
  if (model_.config.io.checkpoint_read && !model_.settings.ancil.updating) return;
  ancil_updater_ = ancil::init_physics_fields(model_, store, nml_, [&]() { store.call("process_soil.1"); }, coarse_aerosol_.get());
}

}  // namespace gungho_model

// ---------------------------------------------------------------------------
// Time step: the state, then slow physics.

namespace gungho_model {

namespace {
const char* const mr_names[nummr] = {"imr_v", "imr_cl", "imr_r", "imr_s", "imr_g", "imr_ci"};  // the port's order
std::string mrn(int i) { return std::string("mr(") + mr_names[i] + ")"; }
std::string mrn_n(int i) { return std::string("mr_n(") + mr_names[i] + ")"; }
std::string dmrn(const std::string& base, int i) { return base + "(" + mr_names[i] + ")"; }
}  // namespace

void AtmPhysics::map_physics_fields() {
  Model& m = model_;
  PhysicsFields& f = *m.physics;
  const int nc = store.ncells, nl = store.nlayers;
  using atm::import_field;
  // the prognostic fields of the step's start
  import_field(store["theta"], m.theta, nc);
  import_field(store["rho"], m.rho, nc);
  import_field(store["exner"], m.exner, nc);
  for (int i = 0; i < nummr; ++i) {
    for (const std::string& n : {mrn(i), mrn_n(i)}) {
      if (!store.has(n)) store.create_like(n, store["theta"]);
      import_field(store[n], m.mr[i], nc);
    }
  }
  // the fields map_physics_fields_alg derives (the model's own for the ones it already makes)
  import_field(store["exner_in_wth"], f.exner_in_wth, nc);
  import_field(store["u_in_w3"], f.u_in_w3, nc);
  import_field(store["v_in_w3"], f.v_in_w3, nc);
  import_field(store["w_in_wth"], f.w_in_wth, nc);
  if (m.settings.smagorinsky.fast_um || m.settings.smagorinsky.outer_um || m.settings.smagorinsky.end_um) {
    // smagorinsky_shear_kernel (map_physics_fields_alg): the 3D shear the boundary layer's blending reads
    lfric::Field sh(m.fs(lfric::FsKind::Wtheta), "shear");
    smagorinsky_shear(m, sh, f.u_physics);
    import_field(store["shear"], sh, nc);
  }
  // (after the shear, whose stencil exchanges u_physics: the exchange also gives each annexed face the owning rank's
  // value, which on several ranks differs from the local one in the last bit)
  import_field(store["u_physics"], f.u_physics, nc);
  if (!rho_in_wth_p_.is_initialised()) rho_in_wth_p_ = lfric::Field(m.fs(lfric::FsKind::Wtheta), "rho_in_wth");
  sample_w3_to_wtheta(m, rho_in_wth_p_, m.rho);
  import_field(store["rho_in_wth"], rho_in_wth_p_, nc);
  {
    // wetrho_in_wth = rho_in_wth * moist_dyn(total_mass)
    atm::Fld& mt = store.create_like("moist_total_mass", store["theta"]);
    import_field(mt, m.moist_dyn[total_mass], nc);
    atm::X_times_Y(store["wetrho_in_wth"], store["rho_in_wth"], mt);
    store.erase("moist_total_mass");
  }
  {
    // sample_wtheta_to_w3 (of the wet density and of theta)
    for (const auto& [to, from] : {std::pair<const char*, const char*>{"wetrho_in_w3", "wetrho_in_wth"}, {"theta_in_w3", "theta"}}) {
      if (!store.has(to)) continue;
      atm::Fld& w3 = store[to];
      const atm::Fld& wt = store[from];
      const double* wtv = wt.r.data();
      double* w3v = w3.r.data();
      for (int c = 0; c < nc; ++c)
        for (int k = 0; k < nl; ++k) {
          const int a = wt.fs->dofmap_host(c, 0) + k, b = wt.fs->dofmap_host(c, 1) + k;
          w3v[w3.fs->dofmap_host(c, 0) + k] = 0.5 * (wtv[a] + wtv[b]);
        }
    }
  }
  {
    // extract_w: velocity_w2v = u_physics at the fifth W2 dof
    atm::Fld& v = store["velocity_w2v"];
    const atm::Fld& u = store["u_physics"];
    const double* uv = u.r.data();
    double* vv = v.r.data();
    for (int c = 0; c < nc; ++c)
      for (int k = 0; k <= nl; ++k) vv[v.fs->dofmap_host(c, 0) + k] = uv[u.fs->dofmap_host(c, 4) + k];
  }
}

namespace {
// day of year (1 to 366) of the Gregorian date origin + seconds
int day_of_year_at(const std::string& origin, long seconds) {
  seconds += origin_sod(origin);
  int y, mo, d;
  if (std::sscanf(origin.c_str(), "%d-%d-%d", &y, &mo, &d) != 3) throw std::runtime_error("atm physics: calendar_origin " + origin);
  // days from civil (Howard Hinnant)
  auto days_from_civil = [](int yy, int mm, int dd) {
    yy -= mm <= 2;
    const long era = (yy >= 0 ? yy : yy - 399) / 400;
    const long yoe = yy - era * 400;
    const long doy = (153 * (mm + (mm > 2 ? -3 : 9)) + 2) / 5 + dd - 1;
    const long doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
    return era * 146097 + doe - 719468;
  };
  const long day = days_from_civil(y, mo, d) + seconds / 86400;
  // civil from days
  const long z = day + 719468;
  const long era = (z >= 0 ? z : z - 146096) / 146097;
  const long doe = z - era * 146097;
  const long yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;
  long yy = yoe + era * 400;
  const long doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
  const long mp = (5 * doy + 2) / 153;
  const long dd = doy - (153 * mp + 2) / 5 + 1;
  const long mm = mp < 10 ? mp + 3 : mp - 9;
  yy += mm <= 2;
  return int(day - days_from_civil(int(yy), 1, 1)) + 1;
}
}  // namespace


namespace {
// The date of the model clock at a number of seconds after the calendar origin: its year, its (one-based) day of the
// year, and its second of the day.
void date_at(const std::string& origin, long seconds, int& year, int& doy, int& sod) {
  seconds += origin_sod(origin);
  int y, mo, d;
  if (std::sscanf(origin.c_str(), "%d-%d-%d", &y, &mo, &d) != 3) throw std::runtime_error("atm physics: calendar_origin " + origin);
  auto days_from_civil = [](int yy, int mm, int dd) {
    yy -= mm <= 2;
    const long era = (yy >= 0 ? yy : yy - 399) / 400;
    const long yoe = yy - era * 400;
    const long doyy = (153 * (mm + (mm > 2 ? -3 : 9)) + 2) / 5 + dd - 1;
    const long doe = yoe * 365 + yoe / 4 - yoe / 100 + doyy;
    return era * 146097 + doe - 719468;
  };
  const long day = days_from_civil(y, mo, d) + seconds / 86400;
  const long z = day + 719468;
  const long era = (z >= 0 ? z : z - 146096) / 146097;
  const long doe = z - era * 146097;
  const long yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;
  long yy = yoe + era * 400;
  const long doyy = doe - (365 * yoe + yoe / 4 - yoe / 100);
  const long mp = (5 * doyy + 2) / 153;
  const long mm = mp < 10 ? mp + 3 : mp - 9;
  yy += mm <= 2;
  year = int(yy);
  doy = int(day - days_from_civil(int(yy), 1, 1)) + 1;
  sod = int(seconds % 86400);
}
}  // namespace

void AtmPhysics::update_ancils(const int timestep) {
  if (ancil_updater_) ancil_updater_->update(store, timestep);
}

// aerosol_ukca_alg (the end of a time step, after map_physics_fields): the UKCA step, GLOMAP-mode dust
// (glomap_mode dust_and_clim) or full UKCA (glomap_mode ukca, chem_scheme offline_ox). The kernel's UKCA set-up
// (um_ukca_init) runs on its first call.
void AtmPhysics::aerosol_ukca() {
  if (nml_.get_string("section_choice", "aerosol", "none") != "um") return;
  const std::string gm = nml_.get_string("aerosol", "glomap_mode", "climatology");
  if (gm != "dust_and_clim" && gm != "ukca") return;
  using namespace atm;
  Model& m = model_;
  Fld& mr_ice = fresh_like("mr_ice", "theta");
  setval_X(mr_ice, store[mrn(imr_s)]);
  if (nml_.get_logical("microphysics", "microphysics_casim", false)) inc_X_plus_Y(mr_ice, store[mrn(imr_ci)]);
  Store::setval(fresh_like("conv_cloud_lwp", "zh"), 0.0);
  Store::setval(fresh_like("surf_albedo", "zh"), 0.0);
  Store::setval(store.has("photol_rates") ? fresh("photol_rates") : store.create("photol_rates"), 0.0);
  // aerosol_ukca_alg runs the photolysis kernels on a chemistry time step before the UKCA kernel: FastJX (photol_kernel)
  // below; the prescribed scheme (pseudo_photol_kernel) cannot be run by the Fortran (UPSTREAM_ISSUES N40). On the steps where neither runs
  // (step 1 is not a chemistry step) the rates are the zeros of the field's start.
  bool fastjx_step = false;
  if (nml_.get_string("chemistry", "chem_scheme", "none") == "strattrop" &&
      nml_.get_string("chemistry", "photol_scheme", "off") != "off") {
    const int chem_ts = nml_.get_int("chemistry", "chem_timestep") / int(nml_.get_real("timestepping", "dt"));
    if (int(m.timestep) % chem_ts == 0) {
      if (nml_.get_string("chemistry", "photol_scheme", "off") != "fastjx")
        throw std::runtime_error("aerosol_ukca: the prescribed photolysis (pseudo_photol_kernel) is not ported: the Fortran cannot run it (UPSTREAM_ISSUES N40)");
      fastjx_step = true;
    }
  }
  // the XIOS date of the step: year, month, day, hour, minute, second, and the (one-based) day of the year
  const std::string origin = calendar_start(nml_);
  const long secs = long(m.timestep) * long(m.settings.dt);
  int year, doy, sod;
  date_at(origin, secs, year, doy, sod);
  static const int mdays[12] = {31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31};
  const bool leap = (year % 4 == 0 && year % 100 != 0) || year % 400 == 0;
  int month = 1, day = doy;
  while (day > mdays[month - 1] + (month == 2 && leap)) day -= mdays[month - 1] + (month == 2 && leap), ++month;
  const int now[7] = {year, month, day, sod / 3600, sod / 60 % 60, sod % 60, doy};
  // ukca_scalar_gas_init_mod's mixing ratios
  static const std::pair<const char*, double> gases[] = {
      {"ccl4", 4.442e-10}, {"cfc113", 4.71e-10}, {"cfc114", 9.62e-11}, {"cfc115", 4.49e-11}, {"cfc11", 1.11e-09},
      {"cfc12", 2.18e-09}, {"ch2br2", 18.0186e-12}, {"chbr3", 6.97904e-12}, {"ch4", 9.697e-07}, {"co2", 5.58e-04},
      {"csul", 1.000e-09}, {"h1202", 3.788e-13}, {"h1211", 2.14e-11}, {"h1301", 1.70e-11}, {"h2", 3.453e-08},
      {"h2402", 3.87e-12}, {"hfc125", 6.937e-12}, {"hfc134a", 5.158e-12}, {"hcfc141b", 4.092e-11},
      {"hcfc142b", 3.637e-11}, {"hcfc22", 2.851e-10}, {"mebr", 3.009e-11}, {"meccl3", 2.775e-10}, {"mecl", 9.378e-10},
      {"n2", 7.547e-01}, {"n2o", 4.800e-07}, {"o2", 2.314e-01}};
  std::map<std::string, Sc> sc = {{"n_req_ukca_diags_3d", 0}, {"model_clock_get_step", int(m.timestep)},
                                  {"timestep_number", int(m.timestep)}};
  static const char* parts[7] = {"year", "month", "day", "hour", "minute", "second", "daynum"};
  for (int i = 0; i < 7; ++i) {
    sc[std::string("current_time_") + parts[i]] = now[i];
    sc[std::string("previous_time_") + parts[i]] = ukca_previous_[i];
  }
  for (const auto& g : gases) sc[std::string("atmospheric_") + g.first] = g.second;
  if (!ukca_geometry_) {
    // get_detj_at_w3_fv(shifted mesh): det J of the shifted cells, levels 0..nlayers, as a Wtheta-like column
    const lfric::Field dj = compute_detj_at_w3_shifted(m);
    const auto dh = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), dj.data());
    Fld& d = store["detj_shifted"];
    for (int c = 0; c < store.nowned; ++c)
      for (int k = 0; k <= store.nlayers; ++k)
        d.r[std::size_t(d.fs->dofmap_host(c, 0) + k)] = dh(dj.fs().dofmap_host(c, 0) + k);
    // get_da_msl_proj (calc_da_msl_proj_code): the area of the cell's top face, projected to mean sea level
    const lfric::Field& da = m.physics->da_at_w2;
    const auto ah = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), da.data());
    const bool sphere = m.meshes.prime->is_spherical();
    const double radius = nml_.get_real("extrusion", "planet_radius");
    const double ratio = radius / (radius + nml_.get_real("extrusion", "domain_height"));
    Fld& ca = store["cell_area"];
    for (int c = 0; c < store.nowned; ++c) {
      const double top = ah(da.fs().dofmap_host(c, 4) + store.nlayers);
      ca.r[std::size_t(ca.fs->dofmap_host(c, 0))] = sphere ? top * (ratio * ratio) : top;
    }
    ukca_geometry_ = true;
  }
  if (fastjx_step) {
    // invoke_7: the aerosol and photolysis-rate fields the FastJX kernel reads; invoke_8: saturation mixing ratio of
    // water (water_only) and the relative humidity fraction, clipped to [0, 1]; invoke_9: the surface albedo from the
    // shortwave fluxes of the last radiation step, then the photolysis rates
    const std::pair<const char*, double> zero_flds[] = {{"sulp_accum", 1.0e-25}, {"sulp_aitken", 1.0e-25},
                                                       {"aod_sulp_accum", 1.0e3}, {"aod_sulp_aitken", 1.0e3},
                                                       {"photol_rates_rts_jo2", 0.0}, {"photol_rates_rts_jo2b", 0.0}};
    for (const auto& z : zero_flds) Store::setval(fresh_like(z.first, "theta"), z.second);
    Fld& msat = fresh_like("msat", "theta");
    Fld& rhf = fresh_like("rel_humid_frac", "theta");
    Store::setval(msat, 0.0);
    Store::setval(rhf, 0.0);
    store.call("msat.1", {{"water_only", true}}, {{"state(igh_t)", "theta"}});
    const Fld& mr_v = store[mrn(imr_v)];
    {
      const double *mv = mr_v.r.data(), *ms = std::as_const(msat).r.data();
      double* rh = rhf.r.data();
      for (std::size_t i = 0; i < rhf.r.size(); ++i) rh[i] = mv[i] / ms[i];
      for (std::size_t i = 0; i < rhf.r.size(); ++i) rh[i] = std::max(0.0, rh[i]);
      for (std::size_t i = 0; i < rhf.r.size(); ++i) rh[i] = std::min(1.0, rh[i]);
    }
    store.call("calc_albedo", {});
    store.call("photol", sc, {{"state(igh_t)", "theta"}, {"state(igh_p)", "exner"}, {"latitude_w3", "latitude"},
                              {"longitude_w3", "longitude"}});
  }
  store.call("aerosol_ukca", sc, {{"state(igh_t)", "theta"}, {"state(igh_p)", "exner"}, {"latitude_w3", "latitude"},
                                  {"longitude_w3", "longitude"}});
  for (int i = 0; i < 7; ++i) ukca_previous_[i] = now[i];
  ukca_aerosol_diags();
}

// pressure_in_wth and temperature_in_wth (slow_physics: for microphysics or radiation)
void AtmPhysics::rad_pressure_temperature() {
  using namespace atm;
  const Settings& s = model_.settings;
  Fld& p = fresh_like("pressure_in_wth", "theta");
  Fld& t = fresh_like("temperature_in_wth", "theta");
  setval_X(p, store["exner_in_wth"]);
  const double inv_kappa = 1.0 / s.kappa;
  for (double& x : p.r) x = std::pow(x, inv_kappa);
  inc_a_times_X(s.p_zero, p);
  X_times_Y(t, store["theta"], store["exner_in_wth"]);
}

// rad_cloud_alg: the cloud fields the radiation and COSP see (only on a radiation or COSP time step)
void AtmPhysics::rad_cloud_alg(bool rad_this, bool rad_inc, bool cosp_this) {
  using namespace atm;
  const Sections sc = sections();
  if (!rad_this && !rad_inc && !cosp_this) return;  // (the fields are empty then: no kernel needs them)
  const std::string rep = nml_.get_string("radiation", "cloud_representation");
  const bool conv_cloud = rep == "combined" || rep == "conv_strat_liq_ice" || rep == "split";
  for (const char* n : {"rand_seed", "n_cloud_layer", "radiative_cloud_fraction", "radiative_conv_fraction", "conv_liquid_fraction",
                        "conv_frozen_fraction", "conv_liquid_mmr", "conv_frozen_mmr", "conv_frozen_number"})
    fresh(n);
  int year, doy, sod;
  date_at(calendar_start(nml_), long(model_.timestep) * long(model_.settings.dt), year, doy, sod);
  // (the day of the year of the xios date is zero-based)
  store.call("rand_seed", {{"year", year}, {"day_of_year", doy - 1}, {"second_of_day", sod}, {"per_deg_lat", 100}});
  if (conv_cloud) {
    const double rmdi = -1073741824.0;
    const double allice = sc.cloud_um ? -20.0 : rmdi, startice = sc.cloud_um ? 263.15 : rmdi;
    store.call("set_rad_cloud", {{"allicetdegc_def", allice}, {"starticetkelvin_def", startice}, {"zero_degrees_celsius", 273.15}});
    if (nml_.get_logical("microphysics", "microphysics_casim", false) && sc.conv_um) {
      // (a new field starts at zero, and the kernel adds to it)
      Store::setval(store["conv_frozen_number"], 0.0);
      store.call("casim_ice_act.2");
    }
  } else {
    // (no_cloud, liquid_and_ice: the large-scale cloud only; the convective cloud fields stay unset)
    setval_X(store["radiative_cloud_fraction"], store["area_fraction"]);
    Store::setval(store["radiative_conv_fraction"], 0.0);
  }
  store.call("set_n_cloud_layer", {{"cloud_fraction_min", 0.001}});
}

// slow_physics_alg's aerosol = 'um' block with coarse_rad_aerosol: the same calls, under the same conditions, on the aerosol mesh
void AtmPhysics::coarse_slow_aerosol() {
  const std::string gm = nml_.get_string("aerosol", "glomap_mode", "climatology");  // (climatology or dust_and_clim: read_aerosol_mesh)
  const bool clim = gm == "climatology" || gm == "dust_and_clim";
  const bool radaer = nml_.get_logical("aerosol", "l_radaer", false);
  const int n_radstep = nml_.raw("radiation", "n_radstep") ? nml_.get_int("radiation", "n_radstep") : 1;
  const int n_radaer_step = nml_.raw("aerosol", "n_radaer_step") ? nml_.get_int("aerosol", "n_radaer_step") : 1;
  CoarseAerosol::Calls calls;
  calls.stratospheric = nml_.get_logical("aerosol", "sulphuric_strat_climatology", false);
  calls.tropopause = calls.stratospheric || (clim && radaer);
  calls.glomap = clim && (nml_.get_string("aerosol", "activation_scheme", "fixed") == "jones" || radaer);
  calls.rad_this_tstep = (int(model_.timestep) - 1) % (n_radaer_step * n_radstep) == 0;
  coarse_aerosol_->slow_aerosol(store, calls);
  if (calls.tropopause) trop_level_diag();
  if (calls.glomap) glomap_aerosol_diags();
}

// radaer_alg: RADAER's modal optical properties for the radiation, every n_radaer_step * n_radstep steps (aerosol = um,
// a GLOMAP mode with l_radaer; slow_physics_alg calls it after illuminate_alg)
void AtmPhysics::radaer_alg() {
  using namespace atm;
  if (nml_.get_string("section_choice", "aerosol", "none") != "um" || !nml_.get_logical("aerosol", "l_radaer", false)) return;
  const std::string gm = nml_.get_string("aerosol", "glomap_mode", "climatology");
  if (gm != "climatology" && gm != "dust_and_clim" && gm != "ukca" && gm != "radaer_test") return;
  const int n_radstep = nml_.get_int("radiation", "n_radstep");
  const int n_radaer_step = nml_.raw("aerosol", "n_radaer_step") ? nml_.get_int("aerosol", "n_radaer_step") : 1;
  if (((int(model_.timestep) - 1) % (n_radaer_step * n_radstep)) != 0) return;
  if (coarse_aerosol_ && coarse_aerosol_->rad()) {  // coarse_rad_aerosol
    const bool depths = radaer_diags_begin(coarse_aerosol_->store);
    coarse_aerosol_->radaer(store);
    if (depths) radaer_diags_end(coarse_aerosol_->store);
    return;
  }
  const bool depths = radaer_diags_begin(store);
  store.call("radaer", {}, {{"dz_in_wth", "dz_wth"}, {"exner_in_w3", "exner"}, {"theta_in_wth", "theta"}});
  if (depths) radaer_diags_end(store);
}

// easyaerosol_alg: the EasyAerosol climatologies as the last aerosol mode of the radiation, every n_radaer_step * n_radstep steps
// (slow_physics_alg calls it after radaer_alg, with easyaerosol_sw or easyaerosol_lw)
void AtmPhysics::easyaerosol_alg() {
  using namespace atm;
  const bool sw = nml_.get_logical("aerosol", "easyaerosol_sw", false), lw = nml_.get_logical("aerosol", "easyaerosol_lw", false);
  if (!sw && !lw) return;
  namespace upi = lfric::physics::um_physics_init_mod;
  namespace soc = lfric::physics::socrates_init_mod;
  const int n_radstep = nml_.get_int("radiation", "n_radstep");
  const int n_radaer_step = nml_.raw("aerosol", "n_radaer_step") ? nml_.get_int("aerosol", "n_radaer_step") : 1;
  if (((int(model_.timestep) - 1) % (n_radaer_step * n_radstep)) != 0) return;
  store.call("easyaerosol_aer", {{"mode_dimen", upi::mode_dimen}});
  if (sw)
    store.call("easyaerosol_sw", {{"n_radaer_mode", upi::n_radaer_mode}, {"n_radaer_step", n_radaer_step}, {"n_sw_band", soc::n_sw_band}});
  if (lw) store.call("easyaerosol_lw", {{"n_radaer_mode", upi::n_radaer_mode}, {"n_lw_band", soc::n_lw_band}});
}

// illuminate_alg: the kernel is not run the first time, and sees the date saved by the call before
void AtmPhysics::illuminate_alg() {
  using namespace atm;
  const Settings& s = model_.settings;
  if (!illuminate_first_call_)
    store.call("illuminate", {{"timestep", int(model_.timestep)}, {"dt", s.dt}, {"current_year", illuminate_year_},
                              {"day_of_year", illuminate_doy_}, {"second_of_day", illuminate_sod_}});
  if (!illuminate_first_call_) write_site("illuminate");  // (the call at the start comes before the first output step)
  int sod;
  date_at(calendar_start(nml_), long(model_.timestep) * long(s.dt), illuminate_year_, illuminate_doy_, sod);
  illuminate_sod_ = double(sod);
  illuminate_first_call_ = false;
}

// cosp_alg: the cosp kernel on the step's atmosphere (after the PC2 response to the radiation)
void AtmPhysics::cosp_alg(bool diag_always_on) {
  using namespace atm;
  const Settings& s = model_.settings;
  // pressure on W3 levels
  Fld& p_w3 = fresh_like("pressure_in_w3", "exner");
  setval_X(p_w3, store["exner"]);
  const double inv_kappa = 1.0 / s.kappa;
  for (double& x : p_w3.r) x = std::pow(x, inv_kappa);
  inc_a_times_X(s.p_zero, p_w3);
  // total ice mass and number fields
  Fld& mr_ice = fresh_like("mr_ice", "theta");
  setval_X(mr_ice, store[mrn_n(imr_s)]);
  fresh_like("n_ice", "theta");
  if (nml_.get_logical("microphysics", "microphysics_casim", false)) {
    inc_X_plus_Y(mr_ice, store[mrn_n(imr_ci)]);
    setval_X(store["n_ice"], store["ni_mphys"]);
    inc_X_plus_Y(store["n_ice"], store["ns_mphys"]);
  }
  // initialise_diags_for_cosp: a diagnostic that is not sampled is an empty field
  struct DiagSpec {
    const char* id;
    int ndata;      // values per dof
    bool wtheta;    // else the 2D mesh
    bool wtheta_multi;
  };
  const int nlev = store.nlayers;
  const int n_subcol = nml_.get_int("cosp", "n_subcol_gen");
  static const DiagSpec specs[] = {
      {"cosp__sunlit_mask", 1, false, false},
      {"cosp__isccp_ctp_tau", 7 * 7, false, false},
      {"cosp__calipso_total_backscatter", 0, true, true},
      {"cosp__calipso_low_cloud", 1, false, false},
      {"cosp__calipso_low_cloud_mask", 1, false, false},
      {"cosp__calipso_mid_cloud", 1, false, false},
      {"cosp__calipso_mid_cloud_mask", 1, false, false},
      {"cosp__calipso_high_cloud", 1, false, false},
      {"cosp__calipso_high_cloud_mask", 1, false, false},
      {"cosp__calipso_cfad_sr_40_lvls", 15 * 40, false, false},
      {"cosp__calipso_cf_40_lvls_liq", 40, false, false},
      {"cosp__calipso_cf_40_lvls_ice", 40, false, false},
      {"cosp__calipso_cf_40_lvls_undet", 40, false, false},
      {"cosp__calipso_cf_40_lvls_mask", 40, false, false},
      {"cosp__cloud_thermal_absorptivity", 1, true, false},
      {"cosp__cloud_solar_extinction", 1, true, false}};
  for (const DiagSpec& d : specs) {
    if (!(diag_always_on || sampled(d.id))) {
      Fld e;
      e.name = d.id;
      e.empty = true;
      e.r.assign(1, 0.0);
      store.add(std::move(e));
    } else if (d.wtheta) {
      Fld& f = store.create_like(d.id, store["theta"]);
      if (d.wtheta_multi) {
        // (the subcolumn axis of the backscatter: n_subcol_gen values at each Wtheta dof)
        f.ndata = n_subcol;
        f.r.assign(f.r.size() * std::size_t(n_subcol), real_unset());
      }
    } else {
      store.create_2d(d.id, d.ndata);
    }
  }
  (void)nlev;
  namespace mi = lfric::physics::mphys_inputs_mod;
  namespace mp = lfric::physics::mphys_psd_mod;
  // (the diagnostics are cosp_alg's local fields: the kernel's outputs; nothing reads them in this phase)
  store.call("cosp", {{"n_subcol_gen", n_subcol}, {"cosp_x1r", mi::x1r}, {"cosp_x2r", mi::x2r}, {"cosp_x1g", mp::x1g},
                      {"cosp_x2g", mp::x2g}, {"cosp_x4g", mp::x4g}});
  // output_diags_for_cosp (cosp_diags_mod.x90), called by cosp_alg when write_diag and use_xios_io: each diagnostic that
  // init_diag made a field of (sampled, or always on) is written in the order of the module, by write_field_generic
  // (a column per owned cell: ndata times the levels values, as the Fortran field holds them).
  // UPSTREAM_ISSUES N35: level 0 of calipso_total_backscatter is never set by the Fortran (cosp_mod fills levels 1 to nlayers of
  // a field dimensioned from level 0). LFRic's field initialiser gives a field that signalling value only when IEEE invalid
  // halting is on (field_real64_mod.F90 322-336), and then XIOS's average stops the Fortran with SIGFPE. The build without the
  // trap that makes the reference file (install/lfric_atm.xios-par-notrap) leaves it uninitialised, so the file holds the heap's
  // leftovers there: not reproducible. The port keeps the signalling NaN it gives every unset value (real_unset), which XIOS
  // averages to NaN; the regression test leaves that one level out of the comparison.
  if (nml_.get_logical("io", "write_diag", false) && nml_.get_logical("io", "use_xios_io", false) && model_.output) {
    for (const DiagSpec& d : specs) {
      const atm::Fld& f = store[d.id];
      if (f.empty) continue;
      const std::size_t ncell = std::size_t(store.ncells);
      if (ncell == 0 || f.r.size() % ncell != 0) throw std::runtime_error("cosp: output of " + std::string(d.id) + ": size is not a multiple of the cells");
      model_.output->write_columns(d.id, f.r.data(), int(f.r.size() / ncell), store.nowned);
    }
  }
  for (const DiagSpec& d : specs) store.erase(d.id);
}

// output_diags_for_bl_extra (bl_extra_diags_mod.x90), called after jules_extra_alg by fast_physics_alg when write_diag and use_xios_io:
// each diagnostic that init_diag made a field of (sampled, or always on) is a 2D field, the others are empty fields; the kernel runs
// when any of the thermal speed, wind gusts, visibility, fog fraction and dew point diagnostics is made, and each is written in the
// module's order.
void AtmPhysics::bl_extra_diags_alg(bool diag_always_on) {
  using namespace atm;
  // (the module's order, which is the order of the writes)
  struct Diag {
    const char* id;
    const char* field;
  };
  static const Diag diags[] = {
      {"turbulence__thermal_speed", "thermal_speed"},
      {"surface__wind_gust", "wind_gust"},
      {"surface__scale_dep_wind_gust", "scale_dep_wind_gust"},
      {"surface__visibility_no_precip", "visibility_no_precip"},
      {"surface__visibility_with_precip", "visibility_with_precip"},
      {"surface__visibility_with_precip_land", "vis_with_precip_land"},
      {"surface__visibility_with_precip_ssi", "vis_with_precip_ssi"},
      {"surface__visibility_with_dust", "visibility_with_dust"},
      {"surface__visibility_with_precip_dust", "visibility_with_precip_dust"},
      {"surface__fog_fraction", "fog_fraction"},
      {"surface__fog_fraction_ssi", "fog_fraction_ssi"},
      {"surface__fog_fraction_land", "fog_fraction_land"},
      {"surface__vis_prob_5km", "vis_prob_5km"},
      {"surface__dew_point", "dew_point"},
      {"surface__dew_point_ssi", "dew_point_ssi"},
      {"surface__dew_point_land", "dew_point_land"}};
  // the murk is written whole when it is sampled (a column per owned cell, as the Fortran field holds it)
  if (sampled("aerosol__murk") && nml_.get_logical("io", "write_diag", false) && nml_.get_logical("io", "use_xios_io", false) && model_.output) {
    const atm::Fld& murk = store["murk"];
    model_.output->write_columns("aerosol__murk", murk.r.data(), int(murk.r.size() / std::size_t(store.ncells)), store.nowned);
  }
  bool any = false;
  std::vector<bool> made;
  for (const Diag& d : diags) {
    const bool flag = diag_always_on || sampled(d.id);
    made.push_back(flag);
    any = any || flag;
    const std::string name = std::string("bl_extra__") + d.field;
    if (flag) {
      store.create_2d(name, 1);
    } else {
      Fld e;
      e.name = name;
      e.empty = true;
      e.r.assign(1, 0.0);
      store.add(std::move(e));
    }
  }
  if (any) {
    store.call("bl_extra_diags", {}, {{"rho_in_w3", "rho"}, {"ms", mrn(imr_s)}, {"mr", mrn(imr_r)}});
    for (std::size_t k = 0; k < std::size(diags); ++k) {
      if (!made[k]) continue;
      const atm::Fld& f = store[std::string("bl_extra__") + diags[k].field];
      model_.output->write_columns(diags[k].id, f.r.data(), int(f.r.size() / std::size_t(store.ncells)), store.nowned);
    }
  }
  for (const Diag& d : diags) store.erase(std::string("bl_extra__") + d.field);
}

// rad_tile_alg: the surface albedos for the radiation
void AtmPhysics::rad_tile_alg(const Sections& sc, bool rad_this, bool rad_inc) {
  using namespace atm;
  namespace soc = lfric::physics::socrates_init_mod;
  if (!(sc.rad || sc.jules)) return;
  const int n_surf_tile = lfric::physics::jules_control_init_mod::n_surf_tile;
  const int n_lw_band = soc::n_lw_band;
  if (sc.rad) {
    store.create_2d("tile_sw_direct_albedo", soc::n_sw_band * n_surf_tile);
    store.create_2d("tile_sw_diffuse_albedo", soc::n_sw_band * n_surf_tile);
  }
  // (without radiation n_lw_band is never set and the Fortran sizes this field from an integer fill, 31173 bands:
  // gigabytes on a large mesh. Only the radiation kernels read it, so one value per column stands in.)
  store.create_2d("tile_lw_albedo", sc.rad ? n_lw_band * n_surf_tile : 1);
  const bool inc_albedos = sc.rad && nml_.get_logical("radiation", "l_inc_radstep", false);
  if (inc_albedos) {
    store.create_2d("tile_swinc_direct_albedo", soc::n_swinc_band * n_surf_tile);
    store.create_2d("tile_swinc_diffuse_albedo", soc::n_swinc_band * n_surf_tile);
    store.create_2d("tile_lwinc_albedo", soc::n_lwinc_band * n_surf_tile);
  }
  if (nml_.get_logical("radiation", "l_planet_grey_surface", false)) {
    if (!sc.rad) throw std::runtime_error("atm physics: l_planet_grey_surface without radiation");
    const double planet_albedo = nml_.get_real("radiation", "planet_albedo");
    const double planet_lw_albedo = 1.0 - nml_.get_real("radiation", "planet_emissivity");
    Store::setval(store["tile_sw_direct_albedo"], planet_albedo);
    Store::setval(store["tile_sw_diffuse_albedo"], planet_albedo);
    Store::setval(store["tile_lw_albedo"], planet_lw_albedo);
    Store::setval(store["tile_lw_grey_albedo"], planet_lw_albedo);
    if (inc_albedos) {
      Store::setval(store["tile_swinc_direct_albedo"], planet_albedo);
      Store::setval(store["tile_swinc_diffuse_albedo"], planet_albedo);
      Store::setval(store["tile_lwinc_albedo"], planet_lw_albedo);
    }
    return;
  }
  if (!sc.jules) throw std::runtime_error("atm physics: rad_tile_alg: when JULES is not used, set l_planet_grey_surface");
  if (sc.rad && rad_this) store.call("sw_rad_tile.1", {{"n_sw_band", soc::n_sw_band}});
  if (inc_albedos && ((model_.timestep - 1) % nml_.get_int("radiation", "n_inc_radstep")) == 0) {
    store.call("sw_rad_tile.2", {{"n_swinc_band", soc::n_swinc_band}});
    store.call("lw_rad_tile.1", {{"n_lwinc_band", soc::n_lwinc_band}});
  }
  store.call("lw_rad_tile.2", {{"n_lw_band", n_lw_band}});
}

// radiation_alg (slow placement, no increments run): thermodynamics, then the shortwave and longwave fluxes
void AtmPhysics::radiation_alg(bool rad_this, bool rad_inc) {
  // radiation_alg's local diagnostic fields are made anew (unset) every step
  for (const char* n : {"lw_up_surf",
    "sw_up_surf",
    "lw_up_toa",
    "sw_up_toa",
    "sw_direct_toa",
    "sw_direct_rts",
    "sw_down_rts",
    "sw_up_rts",
    "lw_down_rts",
    "lw_up_rts",
    "sw_direct_band_rts",
    "sw_down_band_rts",
    "sw_up_band_rts",
    "lw_down_band_rts",
    "lw_up_band_rts",
    "cloud_cover_rts",
    "cloud_fraction_rts",
    "cloud_droplet_re_rts",
    "cloud_top_re_rts",
    "cloud_top_weight_rts",
    "warm_cloud_top_re_rts",
    "warm_cloud_top_weight_rts",
    "liq_cloud_frac_rts",
    "liq_conv_frac_rts",
    "ice_cloud_frac_rts",
    "ice_conv_frac_rts",
    "liq_cloud_mmr_rts",
    "liq_conv_mmr_rts",
    "ice_cloud_mmr_rts",
    "ice_conv_mmr_rts",
    "liq_cloud_path_rts",
    "ice_cloud_path_rts",
    "cloud_absorptivity_rts",
    "cloud_weight_absorptivity_rts",
    "cloud_extinction_rts",
    "cloud_weight_extinction_rts",
    "sw_aer_optical_depth_rts",
    "lw_aer_optical_depth_rts",
    "sw_direct_clear_rts",
    "sw_down_clear_rts",
    "sw_up_clear_rts",
    "lw_down_clear_rts",
    "lw_up_clear_rts",
    "sw_direct_clear_band_rts",
    "sw_down_clear_band_rts",
    "sw_up_clear_band_rts",
    "lw_down_clear_band_rts",
    "lw_up_clear_band_rts",
    "sw_down_clear_surf_rts",
    "sw_up_clear_surf_rts",
    "sw_up_clear_toa_rts",
    "lw_down_clear_surf_rts",
    "lw_up_clear_surf_rts",
    "lw_up_clear_toa_rts",
    "sw_down_clean_surf_rts",
    "sw_up_clean_surf_rts",
    "sw_up_clean_toa_rts",
    "lw_down_clean_surf_rts",
    "lw_up_clean_surf_rts",
    "lw_up_clean_toa_rts",
    "sw_down_clear_clean_surf_rts",
    "sw_up_clear_clean_surf_rts",
    "lw_down_clear_clean_surf_rts",
    "lw_up_clear_clean_surf_rts",
    "sw_up_clear_clean_toa_rts",
    "lw_up_clear_clean_toa_rts",
    "sw_down_uv_surf_rts",
    "sw_down_uv_clear_surf_rts",
    "sw_direct_uv_surf_rts",
    "sw_direct_uv_clear_surf_rts",
    "sw_up_uv_surf_rts",
    "sw_up_uv_clear_surf_rts",
    "photolysis_rates_rts"})
    if (store.has(n)) fresh(n);
  // initialise_diags_for_radiation, of those the port writes. (They are filled on the radiation time steps; the Fortran's hold
  // whatever was in memory on the others, these zero.)
  optional_diagnostics(optional_rad_, [&] {
    for (const char* n : {"cloud_cover_rts", "sw_down_clear_surf_rts", "sw_up_clear_surf_rts", "sw_up_clear_toa_rts", "lw_down_clear_surf_rts",
                          "lw_up_clear_surf_rts", "lw_up_clear_toa_rts", "sw_down_uv_surf_rts", "sw_direct_uv_surf_rts", "sw_up_uv_surf_rts",
                          "sw_down_uv_clear_surf_rts", "sw_direct_uv_clear_surf_rts", "sw_up_uv_clear_surf_rts"})
      optional_diagnostic(std::string("radiation__") + n, n, "2d");
    for (const char* n : {"liq_cloud_frac_rts", "ice_cloud_frac_rts", "liq_cloud_mmr_rts", "ice_cloud_mmr_rts", "sw_aer_optical_depth_rts",
                          "lw_aer_optical_depth_rts"})
      optional_diagnostic(std::string("radiation__") + n, n, "wtheta");
    const bool warm_top = sampled("radiation__warm_cloud_top_re_rts") || sampled("radiation__warm_cloud_top_weight_rts");  // (either needs both)
    for (const char* n : {"warm_cloud_top_re_rts", "warm_cloud_top_weight_rts"}) optional_diagnostic(std::string("radiation__") + n, n, "2d", warm_top);
  });
  using namespace atm;
  Model& m = model_;
  const Settings& s = m.settings;
  const int nc = store.ncells;
  const double dt = s.dt;
  // (h2o_rad_opt 'ancil': the gas is the chemistry field h2o, which the store holds under that name)
  Alias alias = {{"h2o", mrn_n(imr_v)}, {"o3", "ozone"}, {"mr(imr_cl)", mrn_n(imr_cl)}, {"dz_in_wth", "dz_wth"}};
  if (nml_.get_string("radiative_gases", "h2o_rad_opt", "") == "ancil") alias.erase("h2o");
  const bool rad_any = rad_this || rad_inc;
  if (rad_any) {
    fresh("d_mass");
    fresh("layer_heat_capacity");
    fresh("t_layer_boundaries");
    import_field(store["moist_dyn(total_mass)"], m.moist_dyn[total_mass], nc);
    store.call("set_thermodynamic", {{"p_zero", s.p_zero}, {"kappa", s.kappa}, {"gravity", nml_.get_real("planet", "gravity")}, {"cp", s.cp}}, alias);
    Fld& mr_ice = fresh_like("mr_ice", "theta");
    setval_X(mr_ice, store[mrn_n(imr_s)]);
    fresh("n_ice");
    if (nml_.get_logical("microphysics", "microphysics_casim", false)) {
      // the ice and snow number: n_ice = ni_mphys + ns_mphys, and the ice mass includes the cloud ice
      inc_X_plus_Y(mr_ice, store[mrn_n(imr_ci)]);
      setval_X(store["n_ice"], store["ni_mphys"]);
      inc_X_plus_Y(store["n_ice"], store["ns_mphys"]);
    }
  }
  if (rad_this) store.call("sw", {}, alias);
  if (rad_inc) store.call("sw_inc", {{"rad_this_tstep", rad_this}}, alias);
  store.call("sw_mts", {}, alias);
  if (rad_this) store.call("lw", {}, alias);
  if (rad_inc) store.call("lw_inc", {{"rad_this_tstep", rad_this}}, alias);
  store.call("lw_mts", {{"rad_this_tstep", rad_this}}, alias);
  // dtheta_rad = dt sw_heating_rate + dt lw_heating_rate, over exner
  Fld& d = store["dtheta_rad"];
  const Fld& sw = store["sw_heating_rate"];
  const Fld& lw = store["lw_heating_rate"];
  {
    const double *swv = sw.r.data(), *lwv = lw.r.data();
    double* dv = d.r.data();
    for (std::size_t k = 0; k < d.r.size(); ++k) dv[k] = dt * swv[k] + dt * lwv[k];
  }
  inc_X_divideby_Y(d, store["exner_in_wth"]);
  write_site("radiation");
}

// get_da_at_w2 as a physics kernel sees it. The Fortran's is one cached field; the first loop that reads it into
// the depth-1 halo (sample_initial_u at the start, else the wind transport of the first step) exchanges it, which
// also gives each annexed face the owning rank's value (the two cells of a face give values that differ in the last
// bit). The slow physics of the first step, before that transport, sees the local values.
// Only three things read dA into the halo: sample_initial_u (smp_init_wind), the native-W2 wind transport
// (native_w2_wind_transport) and the Smagorinsky stencils. With none of them on (nwp_gal10: dA stays as
// calc_dA_at_w2 left it) nothing ever exchanges it, and the physics sees the local values for the whole run: a
// bl_imp_du input that differed at annexed faces of 6-rank runs, hence the 10 m wind and wind speed (Finding 13).
const lfric::Field& AtmPhysics::da_now(const bool slow) {
  const lfric::Field& da = model_.physics->da_at_w2;
  if (!model_.settings.smp_init_wind && !model_.settings.transport.native_w2_wind_transport &&
      !model_.settings.smagorinsky.on)
    return da;
  if (slow && first_slow_step_ < 0) first_slow_step_ = long(model_.timestep);
  if (slow && long(model_.timestep) == first_slow_step_ && !model_.settings.smp_init_wind) return da;
  if (da.fs().mesh().halo_depth() < 1) return da;
  if (!da_exchanged_.is_initialised()) {
    da_exchanged_ = lfric::Field(da.fs_ptr(), "dA_at_w2_exchanged");
    lfric::builtins::setval_X(da_exchanged_, da);
    da_exchanged_.halo_exchange(1);
  }
  return da_exchanged_;
}

void AtmPhysics::slow_physics(const lfric::Field& du, const lfric::Field& dtheta, const std::array<lfric::Field, nummr>& mr) {
  lfric::physics::resident::next_step();
  store.check_residency();
  using namespace atm;
  Model& m = model_;
  PhysicsFields& f = *m.physics;
  const int nc = store.ncells, nl = store.nlayers;
  const double dt = m.settings.dt;
  const Settings::Physics& p = m.settings.physics;
  (void)du;
  // (gungho_init_fields: the first droplet activation, not when the state came from a checkpoint)
  if (m.timestep == 1 && !starts_from_checkpoint(m) && nml_.get_logical("microphysics", "microphysics_casim", false)) casim_activate_alg(true, "theta");
  const Sections sc = sections();
  if (p.external_forcing && (p.theta_forcing != "temp_tend" && p.theta_forcing != "none" && p.theta_forcing != "nudging"))
    throw std::runtime_error("atm physics: this theta forcing is not ported");
  if (p.external_forcing && ((p.wind_forcing != "none" && p.wind_forcing != "nudging") || p.wind_relaxation || p.vapour_relaxation || p.vapour_forcing_kind != "none"))
    throw std::runtime_error("atm physics: this external forcing is not ported");
  if (sc.cloud_um && !sc.pc2 && nml_.get_string("cloud", "scheme") != "bimodal" && nml_.get_string("cloud", "scheme") != "smith")
    throw std::runtime_error("atm physics: cloud schemes other than pc2, bimodal and smith are not ported");
  planet_constants_mod_init();
  update_tile_temperature();

  Fld& dtheta_s = store["dtheta"];
  Store::setval(dtheta_s, 0.0);
  setval_X(store["exner_wth_n"], store["exner_in_wth"]);
  // the time n cloud fractions for CoMorph
  if (nml_.get_string("convection", "cv_scheme", "gregory_rowntree") == "comorph") {
    setval_X(store["cf_liq_n"], store["liquid_fraction"]);
    setval_X(store["cf_fro_n"], store["frozen_fraction"]);
    setval_X(store["cf_bulk_n"], store["bulk_fraction"]);
  }

  // external_forcing_alg (temp_tend, theta relaxation, geostrophic and vertical advection forcings)
  const bool theta_forcing_done = p.external_forcing && (p.theta_forcing != "none" || p.theta_relaxation || p.vertadvect_forcing);
  const bool pc2_response = theta_forcing_done && sc.pc2 && nml_.get_logical("external_forcing", "pc2_force_response", false);  // (the pc2 force response)
  if (p.external_forcing) {
    const double time_now = double(m.timestep) * dt;
    Fld& dtheta_forcing = fresh_like("dtheta_forcing", "theta");
    Fld& dmv_forcing = fresh_like("dmv_forcing", "theta");
    Fld& dmcl_forcing = fresh_like("dmcl_forcing", "theta");
    Store::setval(dtheta_forcing, 0.0);
    Store::setval(dmv_forcing, 0.0);
    Store::setval(dmcl_forcing, 0.0);
    // the forcings are computed on the model's fields: dtheta_forcing_p_ holds the theta increment
    if (!dtheta_forcing_p_.is_initialised()) dtheta_forcing_p_ = lfric::Field(m.fs(lfric::FsKind::Wtheta), "dtheta_forcing");
    lfric::builtins::setval_c(dtheta_forcing_p_, 0.0);
    lfric::Field du_forcing(du.fs_ptr(), "du_forcing");
    if (p.theta_forcing == "temp_tend") temp_tend_profile(m, dtheta_forcing_p_, f.exner_in_wth, time_now);
    // external_forcing_alg's nudging: the reference fields, the tropopause, and the theta and wind increments
    if (p.theta_forcing == "nudging") nudging_forcing(m, dtheta_forcing_p_, du_forcing, time_now);
    if (p.theta_forcing != "none" && diagnostic_requested("forcing__dtheta_force")) model_.output->write("forcing__dtheta_force", dtheta_forcing_p_);
    if (p.theta_relaxation) theta_relax(m, dtheta_forcing_p_, m.theta, time_now);
    const bool wind_done = p.geostrophic_forcing || p.vertadvect_forcing || p.wind_forcing == "nudging";
    if (p.wind_forcing != "nudging") lfric::builtins::setval_c(du_forcing, 0.0);
    if (p.geostrophic_forcing) geostrophic_forcing(m, du_forcing, time_now);
    if (p.vertadvect_forcing) {
      lfric::Field dmv_p(m.fs(lfric::FsKind::Wtheta), "dmv_forcing"), dmcl_p(m.fs(lfric::FsKind::Wtheta), "dmcl_forcing");
      lfric::builtins::setval_c(dmv_p, 0.0);
      lfric::builtins::setval_c(dmcl_p, 0.0);
      vertadvect_forcing(m, dtheta_forcing_p_, dmv_p, dmcl_p, du_forcing, m.theta, m.mr[imr_v], m.mr[imr_cl], f.u_in_w3, f.v_in_w3,
                         time_now);
      import_field(dmv_forcing, dmv_p, nc);
      import_field(dmcl_forcing, dmcl_p, nc);
    }
    if (theta_forcing_done) import_field(dtheta_forcing, dtheta_forcing_p_, nc);
    if (wind_done) lfric::builtins::inc_X_plus_Y(du, du_forcing);
    if (pc2_response) {
      // pc2_force_response_alg
      Fld& dcfl_forcing = fresh_like("dcfl_forcing", "theta");
      Fld& dbcf_forcing = fresh_like("dbcf_forcing", "theta");
      for (const char* n : {"dtheta_pc2_inc", "dmv_pc2_inc", "dmcl_pc2_inc", "dcfl_pc2_inc", "dbcf_pc2_inc"}) fresh_like(n, "theta");
      store.call("pc2_homogeneous.1", {{"dt", dt}});
      inc_X_plus_Y(dtheta_forcing, store["dtheta_pc2_inc"]);
      inc_X_plus_Y(dmv_forcing, store["dmv_pc2_inc"]);
      inc_X_plus_Y(dmcl_forcing, store["dmcl_pc2_inc"]);
      setval_X(dcfl_forcing, store["dcfl_pc2_inc"]);
      setval_X(dbcf_forcing, store["dbcf_pc2_inc"]);
    }
  }

  // fsd_condensate_alg (f_arr is created again each step)
  if (sc.mphys || sc.rad) {
    if (nml_.get_logical("cloud", "cld_fsd_hill", false)) {
      fresh("f_arr");
      store.call("fsd_condensate");
      if (store.has("sigma_mi")) setval_X(store["sigma_mi"], store["sigma_ml"]);
    }
  }

  // slow_physics_alg with aerosol = 'um' on the model's mesh: locate_tropopause_alg, glomap_aerosol_alg (the
  // GLOMAP climatology's particle properties and cloud droplet number) and strat_aerosol_alg
  if (coarse_aerosol_ && coarse_aerosol_->rad()) {
    if (sc.mphys || sc.rad) coarse_slow_aerosol();
  } else if (nml_.get_string("section_choice", "aerosol", "none") == "um" && (sc.mphys || sc.rad)) {  // (the Fortran's block: UM microphysics or Socrates)
    const std::string gm = nml_.get_string("aerosol", "glomap_mode", "climatology");
    const bool radaer = nml_.get_logical("aerosol", "l_radaer", false);
    const bool strat = nml_.get_logical("aerosol", "sulphuric_strat_climatology", false);
    const bool clim = gm == "climatology" || gm == "dust_and_clim";
    if (strat || ((clim || gm == "ukca" || gm == "radaer_test") && radaer)) {
      fresh("trop_level");
      store.call("locate_tropopause");
      trop_level_diag();
    }
    if (clim && (nml_.get_string("aerosol", "activation_scheme", "fixed") == "jones" || radaer)) {
      Fld& mr_ice = fresh_like("mr_ice", "theta");
      setval_X(mr_ice, store[mrn(imr_s)]);
      if (nml_.get_logical("microphysics", "microphysics_casim", false)) inc_X_plus_Y(mr_ice, store[mrn(imr_ci)]);
      // "Remove any negative values in these fields" (enforce_lower_bound_kernel, 0): the prognostic dust itself, before the kernel reads it
      // and before the transport takes its values after the slow physics
      for (const char* n : {"acc_ins_du", "n_acc_ins", "cor_ins_du", "n_cor_ins"}) atm::clip_negative(store[n], store.nowned);
      const int n_radstep = nml_.raw("radiation", "n_radstep") ? nml_.get_int("radiation", "n_radstep") : 1;
      const int n_radaer_step = nml_.raw("aerosol", "n_radaer_step") ? nml_.get_int("aerosol", "n_radaer_step") : 1;
      const bool rad_this_tstep = (int(m.timestep) - 1) % (n_radaer_step * n_radstep) == 0;
      store.call("glomap_aerosol", {{"rad_this_tstep", rad_this_tstep}}, {{"theta_in_wth", "theta"}, {"mr_n", mrn(imr_v)}});
      glomap_aerosol_diags();
    }
    if (strat) store.call("strat_aerosol.2");
  }

  // dmr_mphys: the increments of the mixing ratios, zero
  for (int i = 0; i < nummr; ++i) {
    Fld& d = fresh_like(dmrn("dmr_mphys", i), "theta");
    Store::setval(d, 0.0);
  }

  // mphys_alg
  if (sc.mphys) {
    for (const char* n : {"dcfl_mphys", "dcff_mphys", "dbcf_mphys"}) Store::setval(fresh_like(n, "theta"), 0.0);
    Store::setval(store["dtheta_mphys"], 0.0);
    for (const char* n : {"superc_liq", "superc_rain", "sfwater", "sfrain", "sfsnow", "ls_graup_3d"})
      if (store.has(n)) fresh(n);
    optional_diagnostics(optional_mphys_, [&] {
      optional_diagnostic("microphysics__refl_tot", "refl_tot", "wtheta");
      optional_diagnostic("microphysics__refl_1km", "refl_1km", "2d");
    });
    if (nml_.get_logical("microphysics", "microphysics_casim", false)) {
      store.call("casim", {}, {{"dry_rho_in_w3", "rho"}, {"dcfl", "dcfl_mphys"}, {"dcff", "dcff_mphys"}, {"dbcf", "dbcf_mphys"},
                               {"theta_inc", "dtheta_mphys"}});
    } else {
      // (mphys_alg: the ice nucleation temperature from the GLOMAP dust, before the scheme)
      if (nml_.get_logical("microphysics", "prog_tnuc", false)) store.call("lsp_prognostic_tnuc");
      store.call("mphys", {}, {{"dry_rho_in_w3", "rho"}});
    }
    if (nml_.get_logical("microphysics", "turb_gen_mixph", false)) store.call("mphys_turb_gen.2", {}, {{"dz_in_wth", "dz_wth"}});
    if (store.has("dmv_mphys")) setval_X(store["dmv_mphys"], store[dmrn("dmr_mphys", imr_v)]);
    if (nml_.get_logical("microphysics", "microphysics_casim", false)) {
      write_site("casim");
    } else {
      write_site("mphys");
      if (nml_.get_string("convection", "cv_scheme", "gregory_rowntree") != "comorph") write_site("mphys_rain");
    }
  }

  // flexchem_alg: before the radiation, which reads the abundances
  if (nml_.get_string("section_choice", "chemistry", "none") == "um" && nml_.get_string("chemistry", "chem_scheme", "none") == "flexchem")
    flexchem_alg();

  // the radiation: the cloud for it, the sun, the albedos, then the fluxes
  bool rad_this = false, rad_inc = false, cosp_this = false, cosp_always = false;
  if (sc.rad) {
    if (nml_.get_string("physics", "radiation_placement") != "slow") throw std::runtime_error("atm physics: radiation_placement other than slow is not ported");
    if (nml_.get_logical("cosp", "l_cosp", false)) {
      // cosp_diags_this_tstep: l_cosp and any COSP diagnostic sampled (diagnostic_to_be_sampled: always when
      // diag_always_on_sampling or not use_xios_io, else when an enabled XIOS file outputs it this step).
      static const char* const cosp_diags[] = {
          "cosp__sunlit_mask", "cosp__isccp_ctp_tau", "cosp__calipso_total_backscatter", "cosp__calipso_low_cloud",
          "cosp__calipso_low_cloud_mask", "cosp__calipso_mid_cloud", "cosp__calipso_mid_cloud_mask",
          "cosp__calipso_high_cloud", "cosp__calipso_high_cloud_mask", "cosp__calipso_cfad_sr_40_lvls",
          "cosp__calipso_cf_40_lvls_liq", "cosp__calipso_cf_40_lvls_ice", "cosp__calipso_cf_40_lvls_undet",
          "cosp__calipso_cf_40_lvls_mask", "cosp__cloud_thermal_absorptivity", "cosp__cloud_solar_extinction"};
      cosp_always = nml_.get_logical("io", "diag_always_on_sampling", false) || !nml_.get_logical("io", "use_xios_io", false);
      cosp_this = cosp_always;
      for (const char* d : cosp_diags) cosp_this = cosp_this || sampled(d);
      // (n_cosp_step other than 1 integrates the lit fraction over several steps: illuminate does not)
      if (cosp_this && nml_.get_int("cosp", "n_cosp_step") != 1) throw std::runtime_error("atm physics: n_cosp_step other than 1 is not ported");
    }
    rad_this = ((m.timestep - 1) % nml_.get_int("radiation", "n_radstep")) == 0;
    // (gungho_driver's step ended the last step with gas_calc_all, at that step's date)
    const double t_gas = double(m.timestep - 1) * dt + gas_start_offset(nml_);
    lfric::physics::socrates_setup::model_seconds_override() = t_gas;
    lfric::physics::socrates_setup::gas_now(nml_, t_gas);
    rad_pressure_temperature();
    rad_inc = nml_.get_logical("radiation", "l_inc_radstep", false) &&
              (rad_this || ((m.timestep - 1) % nml_.get_int("radiation", "n_inc_radstep")) == 0);
    rad_cloud_alg(rad_this, rad_inc, cosp_this);
    illuminate_alg();
    radaer_alg();
    easyaerosol_alg();
  }
  rad_tile_alg(sc, rad_this, rad_inc);
  if (sc.rad) radiation_alg(rad_this, rad_inc);
  if (sc.rad && sc.pc2) {
    // pc2_rad_response_alg: the PC2 response to the radiative heating, dtheta_rad being the only forcing
    for (const char* n : {"dtheta_pc2_rad", "dmcl_pc2_rad", "dcfl_pc2_rad", "dbcf_pc2_rad"}) fresh_like(n, "theta");
    for (const char* n : {"dmv_forcing_rad", "dmcl_forcing_rad"}) Store::setval(fresh_like(n, "theta"), 0.0);
    store.call("pc2_homogeneous.3", {{"dt", dt}},
               {{"dtheta_forcing", "dtheta_rad"}, {"dmv_forcing", "dmv_forcing_rad"}, {"dmcl_forcing", "dmcl_forcing_rad"},
                {"dtheta_pc2_inc", "dtheta_pc2_rad"}, {"dmv_pc2_inc", "dmv_pc2_rad"}, {"dmcl_pc2_inc", "dmcl_pc2_rad"},
                {"dcfl_pc2_inc", "dcfl_pc2_rad"}, {"dbcf_pc2_inc", "dbcf_pc2_rad"}});
  }

  // CFMIP Observation Simulator Package (COSP), after the PC2 response to the radiation
  if (sc.rad && cosp_this) cosp_alg(cosp_always);

  // surf_temp_forcing_alg: the tiles' temperature from the prescribed internal flux
  if (nml_.get_logical("radiation", "l_planet_grey_surface", false) &&
      nml_.get_string("specified_surface", "surf_temp_forcing", "none") == "int_flux")
    surf_temp_forcing_alg();

  // jules_exp_alg
  if (sc.bl) {
    const long seconds = long(m.timestep) * long(dt);
    const std::string origin = calendar_start(nml_);
    // (the surface fluxes are the specified ones only with the specified_scalars boundary condition; else rmdi)
    const std::string flux_bc = nml_.get_string("blayer", "flux_bc_opt", "");
    double flux_h = -1073741824.0, flux_e = -1073741824.0;
    if (flux_bc == "specified_scalars" || flux_bc == "specified_scalars_tstar") {
      // flux_calc_step (gungho_driver's step), at the model time of the step
      const std::string fn = nml_.get_string("specified_surface", "function_name_fluxes");
      if (fn == "constant") {
        flux_h = nml_.get_real_list("specified_surface", "specified_flux_h").at(0);
        flux_e = nml_.get_real_list("specified_surface", "specified_flux_e").at(0);
      } else if (fn == "time_interpolated") {
        double t = double(m.timestep) * dt;
        const std::string units = nml_.get_string("specified_surface", "time_units");
        if (units == "minutes") t = t / 60;
        else if (units == "hours") t = t / 3600;
        else if (units == "days") t = t / 86400;
        else if (units != "seconds") throw std::runtime_error("atm physics: unknown time_units");
        const std::vector<double> times = nml_.get_real_list("specified_surface", "time_data");
        auto interp = [&](const std::vector<double>& v) {
          const int n = int(times.size());
          if (int(v.size()) != n) throw std::runtime_error("atm physics: prof_vary not same size as times");
          if (n == 1 || t <= times[0]) return v[0];
          if (t >= times[n - 1]) return v[n - 1];
          double now = 0.0;
          for (int i = 0; i < n - 1; ++i)
            if (times[i + 1] > t) {
              const double tau = (t - times[i]) / (times[i + 1] - times[i]);
              now = (1 - tau) * v[i] + tau * v[i + 1];
              break;
            }
          return now;
        };
        flux_e = interp(nml_.get_real_list("specified_surface", "specified_flux_e"));
        flux_h = interp(nml_.get_real_list("specified_surface", "specified_flux_h"));
      } else {
        throw std::runtime_error("atm physics: specified surface flux function " + fn + " is not ported");
      }
    }
    for (const char* n : {"recip_l_mo_sea", "rhostar", "t1_sd_2d", "q1_sd_2d"}) fresh(n);
    for (const char* n : {"z0h_eff", "soil_respiration", "chr10m"})
      if (store.has(n)) fresh(n);
    optional_diagnostics(optional_jules_exp_, [&] {
      optional_diagnostic("surface__gross_prim_prod", "gross_prim_prod", "2d");
    });
    Fld& mr_ice = fresh_like("mr_ice", "theta");
    setval_X(mr_ice, store[mrn_n(imr_s)]);
    if (nml_.get_logical("microphysics", "microphysics_casim", false)) inc_X_plus_Y(mr_ice, store[mrn_n(imr_ci)]);
    const int doy = day_of_year_at(origin, seconds) ;
    // (the PSy-lite's exchanges of the fields jules_exp reads by stencil; buddy_sea on reads depth 1)
    for (const char* n : {"u_in_w3", "v_in_w3", "tile_fraction", "sea_u_current_ptr", "sea_v_current_ptr"})
      if (store.has(n) && !store[n].empty) store.halo_exchange(n);
    store.call("jules_exp", {{"day_of_year", doy}, {"second_of_day", int((seconds + origin_sod(origin)) % 86400)}, {"flux_e", flux_e}, {"flux_h", flux_h}});
    write_site("jules_exp");
  }

  // bl_hoc_exp_alg (bl_scheme HoC): the higher-order-closure explicit boundary layer, the W2 copies of rhokm, wetrho
  // and surf_interp (interp_edge), the counter-gradient stress on W2, then the explicit stress on W2
  const bool bl_hoc = sc.bl && nml_.get_string("blayer", "bl_scheme", "Kprof") == "HoC";
  if (bl_hoc) {
    using lfric::FsKind;
    if (nml_.get_string("convection", "cv_scheme", "gregory_rowntree") == "comorph" && sc.conv_um)
      throw std::runtime_error("atm physics: bl_hoc_exp_alg with l_calc_tau_at_p (CoMorph) is not ported");
    for (const char* n : {"master_length", "rhogamu_bl", "rhogamv_bl", "rhogamt_bl", "rhogamq_bl", "tke_shr_prod",
                          "tke_boy_prod", "tke_dissp", "sm25", "sh25", "dbdz", "dvdzm", "fd_taux", "fd_tauy",
                          "rhogamu_w3", "rhogamv_w3", "leonard_klm_tke", "leonard_klh_tke"})
      if (store.has(n)) fresh(n);
    Fld& mr_ice = fresh_like("mr_ice", "theta");
    setval_X(mr_ice, store[mrn_n(imr_s)]);
    if (nml_.get_logical("microphysics", "microphysics_casim", false)) inc_X_plus_Y(mr_ice, store[mrn_n(imr_ci)]);
    store.call("bl_hoc_exp");
    // (the PSy's exchanges of interp_edge's inputs; its loops run to halo depth 1)
    for (const char* n : {"rhokm_bl", "wetrho_in_w3", "surf_interp", "w2_rmultiplicity"}) store.halo_exchange(n);
    const int bl_levels = nml_.get_int("blayer", "bl_levels");
    Store::setval(store["rhokm_w2"], 0.0);
    store.call("interp_edge.1", {{"sw_on", false}, {"n_surf_interp", bl_levels}},
               {{"surf_interp", "rhokm_bl"}, {"surf_interp_w2", "rhokm_w2"}}, store.nhalo1);
    Store::setval(store["wetrho_in_w2"], 0.0);
    store.call("interp_edge.1", {{"sw_on", false}, {"n_surf_interp", bl_levels}},
               {{"surf_interp", "wetrho_in_w3"}, {"surf_interp_w2", "wetrho_in_w2"}}, store.nhalo1);
    Store::setval(store["surf_interp_w2"], 0.0);
    store.call("interp_edge.1", {{"sw_on", true}, {"n_surf_interp", 11}}, {}, store.nhalo1);  // (n_surf_interp of jules_control_init_mod)
    Store::setval(store["tau_w2"], 0.0);
    // rhogam_w2: set_wind of (rhogamu_w3, rhogamv_w3, 0), divided by the face areas
    auto pf = [&](const char* n, FsKind k) -> lfric::Field& {
      auto it = port_tmp_.find(n);
      if (it == port_tmp_.end()) it = port_tmp_.emplace(n, lfric::Field(m.fs(k), n)).first;
      return it->second;
    };
    const auto w2_from_w3 = [&](const char* w2name, const char* xname, const char* yname) {
      Fld& z = fresh_like(std::string(w2name) + "_z", "theta");
      Store::setval(z, 0.0);
      lfric::Field& px = pf(xname, FsKind::W3);
      lfric::Field& py = pf(yname, FsKind::W3);
      lfric::Field& pz = pf((std::string(w2name) + "_z").c_str(), FsKind::Wtheta);
      lfric::Field& pw = pf(w2name, FsKind::W2);
      export_field(store[xname], px, nc);
      export_field(store[yname], py, nc);
      export_field(z, pz, nc);
      set_wind(m, pw, px, py, pz);
      Fld& w2 = store.has(w2name) ? store[w2name] : store.create_like(w2name, store["u_physics"]);
      import_field(w2, pw, nc);
      Fld& dA = store.create_like("dA", w2);
      import_field(dA, da_now(true), nc);
      inc_X_divideby_Y(w2, dA);
      store.erase("dA");
    };
    w2_from_w3("rhogam_w2", "rhogamu_w3", "rhogamv_w3");
    const std::string formdrag = nml_.get_string("jules_surface", "formdrag");
    if (formdrag != "dist_drag" && formdrag != "none") throw std::runtime_error("atm physics: formdrag other than dist_drag and none is not ported");
    if (formdrag == "dist_drag") w2_from_w3("fd_tau_w2", "fd_taux", "fd_tauy");
    store.call("bl_hoc_exp_du.1", {}, {});
    write_site("bl_hoc_exp");
  }

  // bl_exp_alg
  if (sc.bl && !bl_hoc) {
    Fld& mr_ice = fresh_like("mr_ice", "theta");
    setval_X(mr_ice, store[mrn_n(imr_s)]);
    if (nml_.get_logical("microphysics", "microphysics_casim", false)) inc_X_plus_Y(mr_ice, store[mrn_n(imr_ci)]);
    Fld& dtl = fresh_like("dtl_mphys", "theta");
    Fld& dmt = fresh_like("dmt_mphys", "theta");
    X_times_Y(dtl, store["dtheta_mphys"], store["exner_in_wth"]);
    inc_X_minus_bY(dtl, lfric::physics::planet_constants_mod::lcrcp, store[dmrn("dmr_mphys", imr_cl)]);
    X_plus_Y(dmt, store[dmrn("dmr_mphys", imr_v)], store[dmrn("dmr_mphys", imr_cl)]);
    if (!nml_.get_logical("blayer", "noice_in_turb")) {
      inc_X_minus_bY(dtl, lfric::physics::planet_constants_mod::lsrcp, store[dmrn("dmr_mphys", imr_s)]);
      inc_X_minus_bY(dtl, lfric::physics::planet_constants_mod::lsrcp, store[dmrn("dmr_mphys", imr_ci)]);
      inc_X_plus_Y(dmt, store[dmrn("dmr_mphys", imr_s)]);
      inc_X_plus_Y(dmt, store[dmrn("dmr_mphys", imr_ci)]);
    }
    for (const char* n : {"ngstress_w2", "fd_tau_w2", "ngstress_bl", "fd_taux", "fd_tauy", "cape_undilute"})
      if (store.has(n)) fresh(n);
    optional_diagnostics(optional_bl_exp_, [&] {
      optional_diagnostic("turbulence__zht", "zht", "2d");
      optional_diagnostic("turbulence__oblen", "oblen", "2d");
    });
    store.call("bl_exp");
    for (const char* n : {"rhokm_w2", "surf_interp_w2", "ngstress_w2", "wetrho_in_w2", "tau_w2"}) Store::setval(store[n], 0.0);
    // (interp_bl loops to halo depth 1, after the PSy's exchanges of its inputs)
    for (const char* n : {"rhokm_bl", "surf_interp", "ngstress_bl", "wetrho_in_w3", "w2_rmultiplicity"}) store.halo_exchange(n);
    store.call("interp_bl", {}, {}, store.nhalo1);
    const std::string formdrag = nml_.get_string("jules_surface", "formdrag");
    if (formdrag != "dist_drag" && formdrag != "none") throw std::runtime_error("atm physics: formdrag other than dist_drag and none is not ported");
    if (formdrag == "dist_drag") {
      // the distributed-drag stress (fd_taux, fd_tauy) as a W2 field: set_wind, then divided by the face areas
      using lfric::FsKind;
      Fld& fd_tauz = fresh_like("fd_tauz", "theta");
      Store::setval(fd_tauz, 0.0);
      auto pf = [&](const char* n, FsKind k) -> lfric::Field& {
        auto it = port_tmp_.find(n);
        if (it == port_tmp_.end()) it = port_tmp_.emplace(n, lfric::Field(m.fs(k), n)).first;
        return it->second;
      };
      lfric::Field& px = pf("fd_taux", FsKind::W3);
      lfric::Field& py = pf("fd_tauy", FsKind::W3);
      lfric::Field& pz = pf("fd_tauz", FsKind::Wtheta);
      lfric::Field& pw = pf("fd_tau_w2", FsKind::W2);
      export_field(store["fd_taux"], px, nc);
      export_field(store["fd_tauy"], py, nc);
      export_field(fd_tauz, pz, nc);
      set_wind(m, pw, px, py, pz);
      import_field(store["fd_tau_w2"], pw, nc);
      Fld& dA = store.create_like("dA", store["fd_tau_w2"]);
      import_field(dA, da_now(true), nc);
      inc_X_divideby_Y(store["fd_tau_w2"], dA);
      store.erase("dA");
    }
    store.call("bl_exp_du.1", {}, {});
    if (nml_.get_string("convection", "cv_scheme", "gregory_rowntree") == "comorph" && sc.conv_um) {
      // l_calc_tau_at_p (set by CoMorph): the stress at the cell centres, x then y
      Fld& rdz_wth = fresh_like("rdz_wth", "dz_wth");
      setval_X(rdz_wth, store["dz_wth"]);
      for (double& x : rdz_wth.r) x = 1.0 / x;
      for (const char* n : {"taux_land", "tauy_land", "taux_ssi", "tauy_ssi"}) fresh_like(n, "zh");
      Store::setval(store["taux"], 0.0);
      Store::setval(store["tauy"], 0.0);
      store.call("bl_exp_du.2", {}, {{"tauy", "taux"}, {"tauy_land", "taux_land"}, {"tauy_ssi", "taux_ssi"}, {"v_in_w3", "u_in_w3"},
                                     {"fd_tauy", "fd_taux"}, {"sea_v_current", "sea_u_current"}});
      store.call("bl_exp_du.2", {}, {});
    }
    write_site("bl_exp");
  }

  // bm_tau_alg
  if (sc.cloud_um && (nml_.get_string("cloud", "scheme") == "bimodal" || (sc.pc2 && nml_.get_string("cloud", "pc2_init_method") == "bimodal"))) store.call("bm_tau");

  // murk_alg (murk_prognostic): tracer_emission_alg (the monthly emission, scaled by a diurnal factor, the time step and
  // murk_source_scaling, per unit mass and thickness of the layer), then the boundary-layer mixing of the tracer
  if (nml_.get_logical("aerosol", "murk_prognostic", false)) {
    const double amplitude = 0.7;
    const long seconds = long(m.timestep) * long(dt);
    const long sod = (seconds + origin_sod(calendar_start(nml_))) % 86400;
    const double hour = double(sod / 3600), minute = double(sod % 3600 / 60);
    double tstep_factor = 1.0;
    if (amplitude > 0.0) tstep_factor = 1.0 + amplitude * std::cos((hour + minute / 60.0 - 12.0) * lfric::physics::conversions_mod::pi / 12.0);
    tstep_factor = tstep_factor * dt * (nml_.raw("aerosol", "murk_source_scaling") ? nml_.get_real("aerosol", "murk_source_scaling") : 1.0);
    Fld& scaled = fresh_like("murk_scaled_emission", "murk");
    Fld& dz = fresh_like("murk_dz_wth", "murk");
    calc_dz_face(dz, store["height_w3"], store["height_wth"], 1, true, store.ncells, store.nlayers);
    setval_X(scaled, store["murk_source"]);
    inc_a_times_X(tstep_factor, scaled);
    inc_X_divideby_Y(scaled, store["rho_in_wth"]);
    inc_X_divideby_Y(scaled, dz);
    inc_X_plus_Y(store["murk"], scaled);
    store.erase("murk_scaled_emission");
    store.erase("murk_dz_wth");
    store.call("tracer_mix");
  }

  // spectral_gwd_alg (slow placement): the winds' and temperature's increments, then the wind increments as a W2 field
  const bool spectral_gwd = nml_.get_string("section_choice", "spectral_gwd", "none") == "um";
  if (spectral_gwd) {
    using lfric::FsKind;
    if (nml_.get_string("physics", "spectral_gwd_placement", "slow") != "slow") throw std::runtime_error("atm physics: spectral_gwd_placement other than slow is not ported");
    if (nml_.get_logical("physics", "limit_drag_incs", false)) throw std::runtime_error("atm physics: limit_drag_incs is not ported");
    fresh_like("du_spectral_gwd", "u_in_w3");
    fresh_like("dv_spectral_gwd", "u_in_w3");
    fresh_like("dtemp_spectral_gwd", "theta");
    fresh_like("dtheta_spectral_gwd", "theta");
    Fld& totalppn = fresh_like("totalppn", "ls_rain");
    for (const char* n : {"tau_east_spectral_gwd", "tau_south_spectral_gwd", "tau_west_spectral_gwd", "tau_north_spectral_gwd"})
      fresh(n);
    X_plus_Y(totalppn, store["ls_rain"], store["ls_snow"]);
    inc_X_plus_Y(totalppn, store["conv_rain"]);
    inc_X_plus_Y(totalppn, store["conv_snow"]);
    store.call("spectral_gwd", {}, {{"latitude_w3", "latitude"}});
    X_divideby_Y(store["dtheta_spectral_gwd"], store["dtemp_spectral_gwd"], store["exner_in_wth"]);
  }

  // orographic_drag_alg (slow placement): the UM blocking and wave drag over the columns with sub-grid orography
  const bool orog_drag = nml_.get_string("section_choice", "orographic_drag", "none") == "um";
  if (orog_drag) {
    using lfric::FsKind;
    if (nml_.get_string("physics", "orographic_drag_placement", "slow") != "slow")
      throw std::runtime_error("atm physics: orographic_drag_placement other than slow is not ported");
    if (nml_.get_logical("physics", "limit_drag_incs", false)) throw std::runtime_error("atm physics: limit_drag_incs is not ported");
    for (const char* n : {"du_orog_blk", "dv_orog_blk", "du_orog_gwd", "dv_orog_gwd", "du_orographic_drag", "dv_orographic_drag"})
      Store::setval(fresh_like(n, "u_in_w3"), 0.0);
    for (const char* n : {"dtemp_orog_blk", "dtemp_orog_gwd", "dtemp_orographic_drag", "dtheta_orographic_drag"})
      Store::setval(fresh_like(n, "theta"), 0.0);
    Fld& mr_ice = fresh_like("mr_ice", "theta");
    setval_X(mr_ice, store[mrn_n(imr_s)]);
    if (nml_.get_logical("microphysics", "microphysics_casim", false)) inc_X_plus_Y(mr_ice, store[mrn_n(imr_ci)]);
    optional_diagnostics(optional_drag_, [&] {
      for (const char* n : {"taux_orog_blk", "tauy_orog_blk", "taux_orog_gwd", "tauy_orog_gwd"})
        optional_diagnostic(std::string("orographic_drag__") + n, n, "wtheta");
    });
    store.orographic_drag({{"taux_blk", "taux_orog_blk"}, {"tauy_blk", "tauy_orog_blk"}, {"taux_gwd", "taux_orog_gwd"}, {"tauy_gwd", "tauy_orog_gwd"},
                           {"du_blk", "du_orog_blk"}, {"dv_blk", "dv_orog_blk"}, {"du_orog_gwd", "du_orog_gwd"},
                           {"dv_orog_gwd", "dv_orog_gwd"}, {"dtemp_blk", "dtemp_orog_blk"}, {"dtemp_orog_gwd", "dtemp_orog_gwd"},
                           {"u_in_w3", "u_in_w3"}, {"v_in_w3", "v_in_w3"}, {"wetrho_in_w3", "wetrho_in_w3"}, {"theta_in_wth", "theta"},
                           {"exner_in_w3", "exner_in_wth"}, {"sd_orog", "sd_orog"}, {"grad_xx_orog", "grad_xx_orog"},
                           {"grad_xy_orog", "grad_xy_orog"}, {"grad_yy_orog", "grad_yy_orog"}, {"mr_v", mrn_n(imr_v)},
                           {"mr_cl", mrn_n(imr_cl)}, {"mr_ci", "mr_ice"}, {"height_w3", "height_w3"}, {"height_wth", "height_wth"}},
                          (nml_.raw("physics", "gw_segment") ? nml_.get_int("physics", "gw_segment") : 0));
    X_plus_Y(store["du_orographic_drag"], store["du_orog_blk"], store["du_orog_gwd"]);
    X_plus_Y(store["dv_orographic_drag"], store["dv_orog_blk"], store["dv_orog_gwd"]);
    X_plus_Y(store["dtemp_orographic_drag"], store["dtemp_orog_blk"], store["dtemp_orog_gwd"]);
    X_divideby_Y(store["dtheta_orographic_drag"], store["dtemp_orographic_drag"], store["exner_in_wth"]);
    write_site("orographic_drag");
  }

  // slow_physics_alg: the spectral and orographic wind increments mapped to W2 together (map_drag_incs_alg:
  // set_wind, the vertical increment zero); with both schemes their W3 increments are summed first.
  if (spectral_gwd || orog_drag) {
    using lfric::FsKind;
    auto pf = [&](const char* n, FsKind k) -> lfric::Field& {
      auto it = port_tmp_.find(n);
      if (it == port_tmp_.end()) it = port_tmp_.emplace(n, lfric::Field(m.fs(k), n)).first;
      return it->second;
    };
    if (spectral_gwd && orog_drag) {
      inc_X_plus_Y(store["du_spectral_gwd"], store["du_orographic_drag"]);
      inc_X_plus_Y(store["dv_spectral_gwd"], store["dv_orographic_drag"]);
    }
    const char* su = spectral_gwd ? "du_spectral_gwd" : "du_orographic_drag";
    const char* sv = spectral_gwd ? "dv_spectral_gwd" : "dv_orographic_drag";
    lfric::Field& pdu = pf(su, FsKind::W3);
    lfric::Field& pdv = pf(sv, FsKind::W3);
    lfric::Field& pdw = pf("dw_drag_inc", FsKind::Wtheta);
    lfric::Field& pdrag = pf("du_drag_inc", FsKind::W2);
    export_field(store[su], pdu, nc);
    export_field(store[sv], pdv, nc);
    lfric::builtins::setval_c(pdw, 0.0);
    set_wind(m, pdrag, pdu, pdv, pdw);
  }

  // electric_main_alg (electric = 'um', placement 'slow'): the McCaul lightning scheme on the mixing ratios at the
  // start of the step. It makes only diagnostics and its flash potential, which nothing else reads.
  if (nml_.get_string("section_choice", "electric", "none") == "um") {
    if (nml_.get_string("physics", "electric_placement", "slow") != "slow")
      throw std::runtime_error("atm physics: electric_placement other than 'slow' is not ported");
    electric_main(dt);
  }

  // leonard_term_alg (with the UM boundary layer): the Leonard term's increments, from the state at the start of the step
  const bool leonard = nml_.get_logical("mixing", "leonard_term", false) &&
                       nml_.get_string("section_choice", "boundary_layer", "none") == "um";
  if (leonard) {
    using lfric::FsKind;
    if (nml_.get_logical("mixing", "leonard_inc_with_bl", false))
      throw std::runtime_error("atm physics: leonard_inc_with_bl is not ported");
    auto lf = [&](const char* n, FsKind k) -> lfric::Field& {
      auto it = port_tmp_.find(n);
      if (it == port_tmp_.end()) it = port_tmp_.emplace(n, lfric::Field(m.fs(k), n)).first;
      return it->second;
    };
    auto from_store = [&](const std::string& n, FsKind k) -> lfric::Field& {
      lfric::Field& p = lf(("leonard_in_" + n).c_str(), k);
      export_field(store[n], p, nc);
      return p;
    };
    LeonardInputs in{};
    in.mr_v = &from_store(mrn_n(imr_v), FsKind::Wtheta);
    in.mr_cl = &from_store(mrn_n(imr_cl), FsKind::Wtheta);
    in.mr_s = &from_store(mrn_n(imr_s), FsKind::Wtheta);
    in.theta = &m.theta;
    in.u = &m.u;
    in.rho = &m.rho;
    in.exner_in_wth = &from_store("exner_in_wth", FsKind::Wtheta);
    in.wetrho_in_w2 = &from_store("wetrho_in_w2", FsKind::W2);
    in.wetrho_in_w3 = &from_store("wetrho_in_w3", FsKind::W3);
    if (nml_.get_logical("mixing", "leonard_tke", false)) {
      if (!bl_hoc) throw std::runtime_error("atm physics: leonard_tke needs bl_scheme HoC");
      in.klm_tke = &from_store("leonard_klm_tke", FsKind::Wtheta);
      in.klh_tke = &from_store("leonard_klh_tke", FsKind::W3);
    }
    in.velocity_w2v = &from_store("velocity_w2v", FsKind::Wtheta);
    in.dtrdz_tq_bl = &from_store("dtrdz_tq_bl", FsKind::Wtheta);
    in.dtrdz_fd2 = &from_store("dtrdz_fd2", FsKind::W2);
    lfric::Field& mt_inc = lf("mt_inc_leonard", FsKind::Wtheta);
    lfric::Field& thetal_inc = lf("thetal_inc_leonard", FsKind::Wtheta);
    lfric::Field& u_inc = lf("u_inc_leonard", FsKind::W2);
    leonard_term(m, in, mt_inc, thetal_inc, u_inc, nml_.get_real("mixing", "leonard_kl"),
                 nml_.get_logical("mixing", "leonard_inc_ice", false), lfric::physics::nlsizes_namelist_mod::bl_levels, dt);
    import_field(fresh_like("mt_inc_leonard", "theta"), mt_inc, nc);
    import_field(fresh_like("thetal_inc_leonard", "theta"), thetal_inc, nc);
  }

  // methox_alg: the water vapour increment of methane oxidation, from the vapour at the start of the step
  const bool methox = nml_.get_logical("section_choice", "methane_oxidation", false);
  if (methox) {
    fresh_like("dmv_methox", mrn_n(imr_v));
    store.call("methox", {{"dt", dt}}, {{"mr(imr_v)", mrn_n(imr_v)}, {"mr", mrn_n(imr_v)}});
  }

  // The increments of the slow schemes
  if (theta_forcing_done) inc_X_plus_Y(dtheta_s, store["dtheta_forcing"]);
  if (pc2_response) {
    // vapour forcing with the PC2 response
    inc_X_plus_Y(store[mrn(imr_v)], store["dmv_forcing"]);
    inc_X_plus_Y(store[mrn(imr_cl)], store["dmcl_forcing"]);
    inc_X_plus_Y(store["liquid_fraction"], store["dcfl_forcing"]);
    inc_X_plus_Y(store["bulk_fraction"], store["dbcf_forcing"]);
  } else if (theta_forcing_done) {
    inc_X_plus_Y(store[mrn(imr_v)], store["dmv_forcing"]);
  }
  if (p.encorr_usage == "apply") {
    // the energy correction: the temperature increment of the step, as a potential temperature increment
    // (dtheta_encorr = dtemp_encorr / exner_in_wth)
    Fld& dtheta_encorr = fresh_like("dtheta_encorr", "theta");
    Store::setval(dtheta_encorr, dt * m.encorr->temperature_correction_rate);
    inc_X_divideby_Y(dtheta_encorr, store["exner_in_wth"]);
    inc_X_plus_Y(dtheta_s, dtheta_encorr);
  }
  if (sc.mphys) {
    // microphysics
    inc_X_plus_Y(dtheta_s, store["dtheta_mphys"]);
    for (int i = 0; i < nummr; ++i) X_plus_Y(store[mrn(i)], store[dmrn("dmr_mphys", i)], store[mrn(i)]);
    inc_X_plus_Y(store["liquid_fraction"], store["dcfl_mphys"]);
    inc_X_plus_Y(store["frozen_fraction"], store["dcff_mphys"]);
    inc_X_plus_Y(store["bulk_fraction"], store["dbcf_mphys"]);
  }
  if (sc.rad) {
    if (sc.pc2) {
      // update_with_pc2_rad_inc
      inc_X_plus_Y(store["dtheta_rad"], store["dtheta_pc2_rad"]);
      inc_X_plus_Y(store[mrn(imr_v)], store["dmv_pc2_rad"]);
      inc_X_plus_Y(store[mrn(imr_cl)], store["dmcl_pc2_rad"]);
      inc_X_plus_Y(store["liquid_fraction"], store["dcfl_pc2_rad"]);
      inc_X_plus_Y(store["bulk_fraction"], store["dbcf_pc2_rad"]);
    }
    inc_X_plus_Y(dtheta_s, store["dtheta_rad"]);
  }
  if (spectral_gwd) {
    inc_X_plus_Y(dtheta_s, store["dtheta_spectral_gwd"]);
    // (the wind increment goes straight into du, the W2 increment of the slow physics; with orographic drag
    // too, the summed increment is added below)
    if (!orog_drag) lfric::builtins::inc_X_plus_Y(du, port_tmp_.at("du_drag_inc"));
  }
  if (orog_drag) {
    inc_X_plus_Y(dtheta_s, store["dtheta_orographic_drag"]);
    lfric::builtins::inc_X_plus_Y(du, port_tmp_.at("du_drag_inc"));
  }
  if (methox) inc_X_plus_Y(store[mrn(imr_v)], store["dmv_methox"]);
  if (leonard && !nml_.get_logical("mixing", "leonard_inc_with_bl", false)) {
    inc_X_plus_Y(store[mrn(imr_v)], store["mt_inc_leonard"]);
    inc_X_plus_Y(dtheta_s, store["thetal_inc_leonard"]);
    lfric::builtins::inc_X_plus_Y(du, port_tmp_.at("u_inc_leonard"));
  }
  // the end of the slow step: PC2 checks
  if (sc.pc2) setval_X(store["departure_exner_wth"], store["exner_in_wth"]);
  if (sc.pc2 && (sc.mphys || sc.rad)) {
    Fld& theta_updated = fresh_like("theta_updated", "theta");
    setval_X(theta_updated, store["theta"]);
    inc_X_plus_Y(theta_updated, dtheta_s);
    for (const char* n : {"dtheta_pc2_checks", "dmv_pc2_checks", "dmcl_pc2_checks", "dmci_pc2_checks", "dms_pc2_checks", "dcfl_pc2_checks",
                          "dcff_pc2_checks", "dbcf_pc2_checks"})
      fresh_like(n, "theta");
    store.call("pc2_checks.2", {}, {{"theta", "theta_updated"},
                                    {"dtheta_pc2_inc", "dtheta_pc2_checks"}, {"dmv_pc2_inc", "dmv_pc2_checks"},
                                    {"dmcl_pc2_inc", "dmcl_pc2_checks"}, {"dmci_pc2_inc", "dmci_pc2_checks"},
                                    {"dms_pc2_inc", "dms_pc2_checks"}, {"dcfl_pc2_inc", "dcfl_pc2_checks"},
                                    {"dcff_pc2_inc", "dcff_pc2_checks"}, {"dbcf_pc2_inc", "dbcf_pc2_checks"}});
    inc_X_plus_Y(dtheta_s, store["dtheta_pc2_checks"]);
    inc_X_plus_Y(store[mrn(imr_v)], store["dmv_pc2_checks"]);
    inc_X_plus_Y(store[mrn(imr_cl)], store["dmcl_pc2_checks"]);
    inc_X_plus_Y(store[mrn(imr_ci)], store["dmci_pc2_checks"]);
    inc_X_plus_Y(store[mrn(imr_s)], store["dms_pc2_checks"]);
    inc_X_plus_Y(store["liquid_fraction"], store["dcfl_pc2_checks"]);
    inc_X_plus_Y(store["frozen_fraction"], store["dcff_pc2_checks"]);
    inc_X_plus_Y(store["bulk_fraction"], store["dbcf_pc2_checks"]);
  }

  export_field(dtheta_s, dtheta, nc);
  // (a dry run holds no copy of the mixing ratios at this point: they stay zero)
  if (mr[0].is_initialised())
    for (int i = 0; i < nummr; ++i) export_field(store[mrn(i)], mr[i], nc);
  (void)nl;
}

}  // namespace gungho_model

// ---------------------------------------------------------------------------
// Fast physics.

namespace gungho_model {

namespace {
const char* const ice_names[] = {"imr_s", "imr_ci"};
}

void AtmPhysics::fast_physics(const lfric::Field& du, const lfric::Field& dtheta, const lfric::Field& theta_star,
                              const lfric::Field& u_star, int outer, const lfric::Field* u_n) {
  u_n_ = u_n;
  using namespace atm;
  using lfric::FsKind;
  Model& m = model_;
  PhysicsFields& f = *m.physics;
  const int nc = store.ncells;
  if (outer < 1 || outer > m.settings.outer_iterations) throw std::runtime_error("atm physics: fast physics outside the outer iterations");

  auto pf = [&](const char* n, FsKind k) -> lfric::Field& {
    auto it = port_tmp_.find(n);
    if (it == port_tmp_.end()) it = port_tmp_.emplace(n, lfric::Field(m.fs(k), n)).first;
    return it->second;
  };
  auto w2like = [&](const char* name) -> Fld& {
    if (!store.has(name)) return store.create_like(name, store["u_physics"]);
    return store.create_like(name, store["u_physics"]);
  };

  // The mixing ratios as the stepper holds them
  for (int i = 0; i < nummr; ++i) import_field(store[mrn(i)], m.mr[i], nc);
  if (casim_arg_activation() && outer == m.settings.outer_iterations) {
    // The CASIM mechanistic activation works out how much liquid cloud the fast physics has made: the liquid
    // cloud fraction on entry to the fast physics (cf_liq_pre_fast), and the liquid cloud after transport
    // (the timestep's mr_after_adv(imr_cl), which mr(imr_cl) still is here)
    if (!store.has("cf_liq_pre_fast")) fresh_like("cf_liq_pre_fast", "liquid_fraction");
    if (!store.has("m_cl_pre_fast")) fresh_like("m_cl_pre_fast", mrn(imr_cl));
    setval_X(store["cf_liq_pre_fast"], store["liquid_fraction"]);
    setval_X(store["m_cl_pre_fast"], store[mrn(imr_cl)]);
  }
  Fld& theta_latest = store["theta_latest"];
  if (!store.has("u_latest")) store.create_like("u_latest", store["u_physics"]);
  Fld& u_latest = store["u_latest"];
  {
    Fld& ts = store.create_like("theta_star", store["theta"]);
    import_field(ts, theta_star, nc);
    Fld& us = w2like("u_star");
    import_field(us, u_star, nc);
    setval_X(theta_latest, ts);
    setval_X(u_latest, us);
  }
  if (!store.has("du")) w2like("du");
  Fld& dtheta_s = store["dtheta"];

  const Sections sc = sections();
  if (sc.conv_um && sc.cv_scheme != "gregory_rowntree" && sc.cv_scheme != "lambert_lewis" && sc.cv_scheme != "comorph")
    throw std::runtime_error("atm physics: cv_scheme " + sc.cv_scheme + " is not ported");
  if (sc.conv_um && sc.cv_scheme == "lambert_lewis") {
    // conv_ll_alg: the kernel, then dbcf_conv = dcfl_conv and du = 0
    export_field(u_latest, pf("u_latest", FsKind::W2), nc);
    Fld& du_s = w2like("du");
    Store::setval(du_s, 0.0);
    store.call("conv_ll");
    if (outer == m.settings.outer_iterations) write_site("conv_ll");
    setval_X(store["dbcf_conv"], store["dcfl_conv"]);
    export_field(du_s, du, nc);
  }
  if (sc.cv_scheme == "comorph") {
    // convective cloud fields start at zero (comorph may update them only at some points)
    for (const char* n : {"cca", "ccw"}) Store::setval(store[n], 0.0);
  }
  if (nml_.get_string("physics", "blayer_placement", "fast") == "b4conv") throw std::runtime_error("atm physics: blayer_placement b4conv is not ported");
  // (with 'slow' the Fortran calls these from slow_physics_alg and not from here)
  if (sc.bl && nml_.get_string("physics", "blayer_placement", "fast") != "fast")
    throw std::runtime_error("atm physics: blayer_placement other than fast is not ported");
  if (sc.conv_um && nml_.get_string("physics", "convection_placement", "fast") != "fast")
    throw std::runtime_error("atm physics: convection_placement other than fast is not ported");
  // Balance the cloud before the rest of the fast physics
  if (nml_.get_logical("cloud", "cloud_call_b4_conv", false) && sc.cloud_um) {
    if (!sc.pc2) throw std::runtime_error("atm physics: cloud_call_b4_conv other than with pc2 is not ported");
    import_field(dtheta_s, dtheta, nc);  // (the slow physics' increment, which the stepper passes on)
    cloud_update(theta_star, theta_star, theta_star, dtheta, true);
    inc_X_plus_Y(theta_latest, dtheta_s);
    setval_X(store["departure_exner_wth"], store["exner_in_wth"]);
  }
  if (nml_.get_logical("microphysics", "l_mcr_precfrac", false) && nml_.get_logical("microphysics", "l_improve_precfrac_checks", false))
    store.call("lsp_precfrac_checks.1");
  // conv_gr_alg / conv_comorph_alg
  if (sc.conv_um && (sc.cv_scheme == "gregory_rowntree" || sc.cv_scheme == "comorph")) {
    const bool comorph = sc.cv_scheme == "comorph";
    Fld& mr_ice = fresh_like("mr_ice", "theta");
    setval_X(mr_ice, store[mrn(imr_s)]);
    if (!comorph && nml_.get_logical("microphysics", "microphysics_casim", false)) inc_X_plus_Y(mr_ice, store[mrn(imr_ci)]);
    export_field(u_latest, pf("u_latest", FsKind::W2), nc);
    lfric::Field& pu = pf("u_in_w3_latest", FsKind::W3);
    lfric::Field& pv = pf("v_in_w3_latest", FsKind::W3);
    lfric::Field& pw = pf("w_in_w3_latest", FsKind::W3);
    map_physics_winds_of(m, pu, pv, pw, pf("u_latest", FsKind::W2));
    import_field(fresh_like("u_in_w3_latest", "u_in_w3"), pu, nc);
    import_field(fresh_like("v_in_w3_latest", "u_in_w3"), pv, nc);
    // (CoMorph keeps these fields from step to step: only the points where it convects are rewritten)
    if (!comorph)
    for (const char* n : {"dt_conv", "dmv_conv", "dmcl_conv", "dms_conv", "dcfl_conv", "dcff_conv", "dbcf_conv", "du_conv", "dv_conv", "massflux_up",
                          "massflux_down", "cape_diluted", "conv_rain", "conv_rain_3d", "conv_snow", "conv_snow_3d", "cca_2d"})
      if (store.has(n)) Store::setval(store[n], 0.0);
    // (initialise_diags_for_conv: cv_base is zeroed because the kernel tests it, cv_top is overwritten)
    if (!comorph) Store::setval(fresh("cv_base"), 0.0);
    optional_diagnostics(optional_conv_, [&] {
      convection_diagnostics(comorph);
    });
    store.call(comorph ? "conv_comorph" : "conv_gr", {{"outer", outer}});
    if (outer == m.settings.outer_iterations) write_site(comorph ? "conv_comorph" : "conv_gr");
    // set_wind of the convective wind increments (the vertical one zero) into du
    lfric::Field& pdu = pf("du_conv", FsKind::W3);
    lfric::Field& pdv = pf("dv_conv", FsKind::W3);
    lfric::Field& pdw = pf("dw_conv", FsKind::Wtheta);
    export_field(store["du_conv"], pdu, nc);
    export_field(store["dv_conv"], pdv, nc);
    lfric::builtins::setval_c(pdw, 0.0);
    set_wind(m, du, pdu, pdv, pdw);
    Fld& du_s = w2like("du");
    import_field(du_s, du, nc);
  }
  if (sc.conv_um) {
    if (sc.pc2)
      pc2_conv_coupling_alg();
    else
      inc_X_plus_Y(store[mrn(imr_v)], store["dmv_conv"]);
    // dtheta = dt_conv / exner_in_wth, and the state moves on by the convective increments
    X_divideby_Y(dtheta_s, store["dt_conv"], store["exner_in_wth"]);
    inc_X_plus_Y(theta_latest, dtheta_s);
    inc_X_plus_Y(u_latest, store["du"]);
  }
  if (sc.bl) {
    bl_imp_alg(outer);
    inc_X_plus_Y(theta_latest, dtheta_s);
    inc_X_plus_Y(u_latest, store["du"]);
  }

  // jules_extra_alg
  if (sc.bl && sc.jules && outer == m.settings.outer_iterations) {
    // initialise_diags_for_jules_soil: these two are fields when a file takes them (the throughfall for its average too)
    optional_diagnostics(optional_soil_, [&] {
      optional_diagnostic("soil__soil_moisture_content", "soil_moisture_content", "2d");
      optional_diagnostic("surface__throughfall", "throughfall", "canopy_water", sampled("surface__grid_throughfall"));
    });
    if (sampled("snow__grid_snow_mass"))
      Store::setval(store.create_like("grid_snow_mass", store["zh"]), 0.0);
    else
      store.create("grid_snow_mass");
    store.call("jules_extra");
    if (nml_.get_logical("surface", "lake_water_conservation", false)) lake_water_correction();
    write_site("jules_extra");
    if (nml_.get_logical("io", "write_diag", false) && nml_.get_logical("io", "use_xios_io", false) && model_.output)
      bl_extra_diags_alg(nml_.get_logical("io", "diag_always_on_sampling", false));
  }

  // Stochastic physics (stochastic_physics_placement 'fast')
  stochastic_physics(outer);

  X_minus_Y(dtheta_s, theta_latest, store["theta_star"]);
  X_minus_Y(store["du"], u_latest, store["u_star"]);
  if (m.settings.smagorinsky.fast_um) {
    // smagorinsky_alg (placement fast): the horizontal mixing of theta_star, the vapour and cloud liquid and u_star, with the
    // boundary layer's diffusion coefficients, over the density of the start of the step
    const double dt = m.settings.dt;
    auto wt = [&](const char* n) { return lfric::Field(m.fs(FsKind::Wtheta), n); };
    lfric::Field th_f = wt("smag_theta"), mv_f = wt("smag_mv"), mc_f = wt("smag_mcl"), vh_f = wt("smag_visc_h"), vm_f = wt("smag_visc_m"),
                 rw_f = wt("smag_rho_in_wth"), o_th = wt("smag_dtheta"), o_mv = wt("smag_dmv"), o_mc = wt("smag_dmcl");
    lfric::Field u_f(m.fs(FsKind::W2), "smag_u"), o_u(m.fs(FsKind::W2), "smag_du");
    export_field(store["theta_star"], th_f, nc);
    export_field(store[mrn(imr_v)], mv_f, nc);
    export_field(store[mrn(imr_cl)], mc_f, nc);
    export_field(store["visc_h"], vh_f, nc);
    export_field(store["visc_m"], vm_f, nc);
    export_field(store["rho_in_wth"], rw_f, nc);
    export_field(store["u_star"], u_f, nc);
    smagorinsky_fast(m, th_f, u_f, m.rho, mv_f, mc_f, vh_f, vm_f, rw_f, dt, o_th, o_mv, o_mc, o_u);
    import_field(fresh_like("smag_dtheta", "theta"), o_th, nc);
    import_field(fresh_like("smag_dmv", "theta"), o_mv, nc);
    import_field(fresh_like("smag_dmcl", "theta"), o_mc, nc);
    import_field(w2like("smag_du"), o_u, nc);
    if (nml_.get_logical("cloud", "pc2_turb_horiz", false)) {
      // the PC2 response to the Smagorinsky increments: pc2_force_response_alg
      Fld& b4 = fresh_like("theta_b4smag", "theta");
      X_plus_Y(b4, store["theta_star"], dtheta_s);
      for (const char* n : {"dtheta_pc2_inc", "dmv_pc2_inc", "dmcl_pc2_inc", "dcfl_pc2_inc", "dbcf_pc2_inc"}) fresh_like(n, "theta");
      store.call("pc2_homogeneous.1", {{"dt", dt}},
                 {{"mr_n(imr_v)", mrn(imr_v)}, {"mr_n(imr_cl)", mrn(imr_cl)}, {"theta", "theta_b4smag"}, {"dtheta_forcing", "smag_dtheta"},
                  {"dmv_forcing", "smag_dmv"}, {"dmcl_forcing", "smag_dmcl"}});
      inc_X_plus_Y(store["smag_dtheta"], store["dtheta_pc2_inc"]);
      inc_X_plus_Y(store["smag_dmv"], store["dmv_pc2_inc"]);
      inc_X_plus_Y(store["smag_dmcl"], store["dmcl_pc2_inc"]);
      inc_X_plus_Y(store["liquid_fraction"], store["dcfl_pc2_inc"]);
      inc_X_plus_Y(store["bulk_fraction"], store["dbcf_pc2_inc"]);
    }
    inc_X_plus_Y(store[mrn(imr_v)], store["smag_dmv"]);
    inc_X_plus_Y(store[mrn(imr_cl)], store["smag_dmcl"]);
    if (m.settings.physics.write_conservation_diag && m.settings.moisture_formulation != "dry") {
      // smagorinsky_alg's water budget, with the mixing ratios the fast physics holds
      std::array<lfric::Field, nummr> mr_s;
      for (int i = 0; i < nummr; ++i) {
        mr_s[i] = lfric::Field(m.mr[i].fs_ptr(), "mr_smag");
        export_field(store[mrn(i)], mr_s[i], nc);
      }
      moisture_conservation(m, m.rho, mr_s, "After mixing");
    }
    inc_X_plus_Y(dtheta_s, store["smag_dtheta"]);
    inc_X_plus_Y(store["du"], store["smag_du"]);
  }
  export_field(dtheta_s, dtheta, nc);
  export_field(store["du"], du, nc);
  for (int i = 0; i < nummr; ++i) export_field(store[mrn(i)], m.mr[i], nc);
  (void)f;
}

// electric_main_kernel (with calc_wp, define_storm and flash_rate/fr_mccaul of the UM): electric_method = em_mccaul,
// storm_definition = graupel_and_ice, as um_physics_init sets them for electric = 'um'.
void AtmPhysics::electric_main(const double dt) {
  using namespace atm;
  const int nl = store.nlayers;
  if (!store.has("flash_potential")) {
    Fld& f = store.create_2d("flash_potential", 1);
    std::fill(f.r.begin(), f.r.end(), 0.0);  // init_electric_fields_alg
  }
  Fld& fp = store["flash_potential"];
  const Fld &mi = store[mrn_n(imr_ci)], &ms = store[mrn_n(imr_s)], &mg = store[mrn_n(imr_g)], &th = store["theta"],
            &ex = store["exner_in_wth"], &w = store["w_in_wth"], &rho = store["rho_in_wth"], &dz = store["dz_wth"];
  const bool casim = nml_.get_logical("microphysics", "microphysics_casim", false);
  const double k1 = casim ? 0.21 : 0.042, k2 = casim ? 0.60 : 0.20;
  constexpr double gwp_thresh = 0.2, tiwp_thresh = 1.0, flashmin = 1.0e-10;
  constexpr double min2sec = 1.0 / 60.0, fivemin2sec = min2sec / 5.0, kg_to_g = 1000.0, minus15 = 273.15 - 15.0,
                   mccaul_r1 = 0.95, mccaul_r2 = 0.05;
  const bool qcf2 = lfric::physics::pc2_checks_options_mod::l_mcr_qcf2;
  std::vector<double> t(nl + 1), qg(nl + 1), rhodz(nl + 1), wk(nl + 1);
  const double *thv = th.r.data(), *exv = ex.r.data(), *wv = w.r.data(), *mgv = mg.r.data(), *rhov = rho.r.data(), *dzv = dz.r.data(),
               *msv = ms.r.data(), *miv = qcf2 ? mi.r.data() : nullptr;
  for (int c = 0; c < store.nowned; ++c) {
    const int mw = th.fs->dofmap_host(c, 0), m2 = fp.fs->dofmap_host(c, 0);
    double gwp = 0.0, tiwp = 0.0;
    for (int k = 1; k <= nl; ++k) {
      t[k] = thv[mw + k] * exv[mw + k];  // X_times_Y(t_local, theta, exner_in_wth)
      wk[k] = wv[mw + k];
      qg[k] = mgv[mw + k];
      rhodz[k] = rhov[mw + k] * dzv[mw + k];  // X_times_Y(rhodz_dry, rho_in_wth, dz_in_wth)
    }
    for (int k = 1; k <= nl; ++k)  // calc_wp
      if (qg[k] > 0.0) gwp = gwp + rhodz[k] * qg[k];
    for (int k = 1; k <= nl; ++k) {
      const double qcf = qcf2 ? msv[mw + k] + miv[mw + k] : msv[mw + k];
      if (qcf > 0.0) tiwp = tiwp + rhodz[k] * qcf;
    }
    const bool storm = gwp > gwp_thresh || tiwp > tiwp_thresh;  // define_storm
    double total_fr = 0.0;
    if (storm) {  // fr_mccaul
      int m15l = -999;
      for (int k = nl; k >= 1; --k)
        if (t[k] > minus15) {
          m15l = k + 1;
          break;
        }
      double flash1 = 0.0;
      if (!(m15l > nl - 2 || m15l < 2)) flash1 = std::max(0.0, k1 * wk[m15l] * (kg_to_g * qg[m15l]));
      const double flash2 = std::max(0.0, k2 * (gwp + tiwp));
      total_fr = fivemin2sec * (mccaul_r1 * flash1 + mccaul_r2 * flash2);
    }
    double flash_pot = fp.r[m2] + total_fr * dt;
    if (storm) {
      if (flash_pot >= 1.0) flash_pot = flash_pot - std::floor(flash_pot);
    } else {
      flash_pot = 0.0;
    }
    fp.r[m2] = flash_pot >= flashmin ? flash_pot : 0.0;
  }
}

// surf_temp_forcing_alg with surf_temp_forcing 'int_flux': internal_flux_kernel, the temperature at which each surface tile radiates away the
// internal flux (positive upwards) and what it absorbs of the radiation.
void AtmPhysics::surf_temp_forcing_alg() {
  using namespace atm;
  constexpr double stefan_boltzmann = 5.670374419e-08;  // science_chemistry_constants_mod
  const int n_surf_tile = lfric::physics::jules_control_init_mod::n_surf_tile;
  const double planet_emissivity = nml_.get_real("radiation", "planet_emissivity");
  const Fld &lw_down_surf = store["lw_down_surf"], &sw_down_surf = store["sw_down_surf"], &sw_up_tile = store["sw_up_tile"],
            &internal_flux = store["internal_flux"];
  Fld& tile_temperature = store["tile_temperature"];
  for (const Fld* f : {&lw_down_surf, &sw_down_surf, &sw_up_tile, &internal_flux, static_cast<const Fld*>(&tile_temperature)})
    if (f->empty) throw std::runtime_error("atm physics: surf_temp_forcing: the field " + f->name + " is empty");
  if (tile_temperature.ndata != n_surf_tile || sw_up_tile.ndata != n_surf_tile)
    throw std::runtime_error("atm physics: surf_temp_forcing: the fields have not one value per surface tile");
  for (int c = 0; c < store.nowned; ++c) {
    const std::size_t d2 = std::size_t(lw_down_surf.fs->dofmap_host(c, 0));
    const std::size_t dt = std::size_t(tile_temperature.fs->dofmap_host(c, 0)) * std::size_t(n_surf_tile);
    for (int i = 0; i < n_surf_tile; ++i) {
      // the net radiation without the longwave the tile emits
      const double rad_sum = sw_down_surf.r[d2] - sw_up_tile.r[dt + std::size_t(i)] + lw_down_surf.r[d2] * planet_emissivity;
      tile_temperature.r[dt + std::size_t(i)] =
          std::pow((internal_flux.r[d2] + rad_sum) / (planet_emissivity * stefan_boltzmann), 0.25);
    }
  }
}

// flexchem_alg_mod: flexchem_bs1999_kernel_type over the owned columns, then the diagnostics (written to no file here).
void AtmPhysics::flexchem_alg() {
  using namespace atm;
  const std::string opt = nml_.get_string("chemistry", "flexchem_opt", "none");
  if (opt == "none") return;
  if (opt != "bs1999") throw std::runtime_error("atm physics: flexchem_opt '" + opt + "' is not ported");
  rad_pressure_temperature();
  const Fld &p = store["pressure_in_wth"], &t = store["temperature_in_wth"];
  Fld &h2o = store["h2o"], &co = store["co"], &ch4 = store["ch4"], &nh3 = store["nh3"], &h2 = store["h2"], &he = store["he"],
      &cs = store["cs"], &k = store["k"], &li = store["li"], &na = store["na"], &rb = store["rb"], &tio = store["tio"],
      &vo = store["vo"];
  for (const Fld* f : {&h2o, &co, &ch4, &nh3, &h2, &he, &cs, &k, &li, &na, &rb, &tio, &vo})
    if (f->empty) throw std::runtime_error("atm physics: flexchem needs the gas " + f->name + " set to 'ancil' in radiative_gases");
  for (int c = 0; c < store.nowned; ++c) {
    const int32_t map_wth = p.fs->dofmap_host(c, 0) + 1;
    lfric::physics::flexchem_bs1999_code(store.nlayers, p.r.data(), t.r.data(), h2o.r.data(), co.r.data(), ch4.r.data(),
                                         nh3.r.data(), h2.r.data(), he.r.data(), tio.r.data(), vo.r.data(), na.r.data(),
                                         k.r.data(), li.r.data(), rb.r.data(), cs.r.data(), 2, int32_t(p.r.size()), &map_wth);
  }
  write_site("flexchem");
}

void AtmPhysics::smagorinsky_outer(const lfric::Field& theta, const lfric::Field& u, const lfric::Field& rho,
                                   const lfric::Field& dtheta, const lfric::Field& du) {
  using namespace atm;
  using lfric::FsKind;
  Model& m = model_;
  const int nc = store.ncells;
  if (nml_.get_logical("cloud", "pc2_turb_horiz", false))
    throw std::runtime_error("atm physics: pc2_turb_horiz with smagorinsky_placement = 'outer' is not ported");
  const double dt = m.settings.dt;
  auto wt = [&](const char* n) { return lfric::Field(m.fs(FsKind::Wtheta), n); };
  lfric::Field vh_f = wt("smag_visc_h"), vm_f = wt("smag_visc_m"), rw_f = wt("smag_rho_in_wth"), o_th = wt("smag_dtheta"),
               o_mv = wt("smag_dmv"), o_mc = wt("smag_dmcl");
  lfric::Field o_u(m.fs(FsKind::W2), "smag_du");
  export_field(store["visc_h"], vh_f, nc);
  export_field(store["visc_m"], vm_f, nc);
  export_field(store["rho_in_wth"], rw_f, nc);
  smagorinsky_fast(m, theta, u, rho, m.mr[imr_v], m.mr[imr_cl], vh_f, vm_f, rw_f, dt, o_th, o_mv, o_mc, o_u);
  lfric::builtins::inc_X_plus_Y(m.mr[imr_v], o_mv);
  lfric::builtins::inc_X_plus_Y(m.mr[imr_cl], o_mc);
  if (m.settings.physics.write_conservation_diag && m.settings.moisture_formulation != "dry")
    moisture_conservation(m, rho, m.mr, "After mixing");
  lfric::builtins::inc_X_plus_Y(dtheta, o_th);
  lfric::builtins::inc_X_plus_Y(du, o_u);
}

// mixing_alg with smagorinsky_placement = 'end' and the UM boundary layer: smagorinsky_alg's increments (with the
// boundary layer's coefficients) added to theta, the wind and, inside, the vapour and cloud liquid.
void AtmPhysics::smagorinsky_end(const lfric::Field& theta, const lfric::Field& u, const lfric::Field& rho) {
  if (nml_.get_logical("cloud", "pc2_turb_horiz", false))
    throw std::runtime_error("atm physics: pc2_turb_horiz with smagorinsky_placement = 'end' is not ported");
  const lfric::Field dtheta(theta.fs_ptr(), "dtheta_mixing"), du(u.fs_ptr(), "du_mixing");
  lfric::builtins::setval_c(dtheta, 0.0);
  lfric::builtins::setval_c(du, 0.0);
  smagorinsky_outer(theta, u, rho, dtheta, du);
  lfric::builtins::inc_X_plus_Y(theta, dtheta);
  lfric::builtins::inc_X_plus_Y(u, du);
}

void AtmPhysics::pc2_conv_coupling_alg() {
  using namespace atm;
  const double dt = model_.settings.dt;
  planet_constants_mod_init();
  store.call("pc2_conv_coupling.2", {{"dt", dt}});
  inc_X_plus_Y(store[mrn(imr_v)], store["dmv_conv"]);
  inc_X_plus_Y(store[mrn(imr_cl)], store["dmcl_conv"]);
  inc_X_plus_Y(store["liquid_fraction"], store["dcfl_conv"]);
  inc_X_plus_Y(store["frozen_fraction"], store["dcff_conv"]);
  inc_X_plus_Y(store["bulk_fraction"], store["dbcf_conv"]);
  if (nml_.get_logical("microphysics", "microphysics_casim", false) && sections().cv_scheme != "comorph") {
    // casim_conv_inc: any convective source goes to the ice cloud and a sink is taken from the snow
    inc_X_plus_Y(store[mrn(imr_ci)], store["dms_conv"]);
    const std::size_t n = store[mrn(imr_ci)].r.size();
    double* ci = store[mrn(imr_ci)].r.data();
    double* sn = store[mrn(imr_s)].r.data();
    for (std::size_t i = 0; i < n; ++i)
      if (ci[i] < 0.0) {
        sn[i] = sn[i] + ci[i];
        ci[i] = 0.0;
      }
  } else {
    inc_X_plus_Y(store[mrn(imr_s)], store["dms_conv"]);
  }
}

void AtmPhysics::bl_imp_alg(int outer) {
  using namespace atm;
  using lfric::FsKind;
  Model& m = model_;
  PhysicsFields& f = *m.physics;
  const int nc = store.ncells;
  auto pf = [&](const char* n, FsKind k) -> lfric::Field& {
    auto it = port_tmp_.find(n);
    if (it == port_tmp_.end()) it = port_tmp_.emplace(n, lfric::Field(m.fs(k), n)).first;
    return it->second;
  };
  Fld& theta_latest = store["theta_latest"];
  Fld& u_latest = store["u_latest"];
  (void)theta_latest;

  // the implicit stress and the wind increment on the faces
  {
    Fld& dissip = store.create_like("dissip", store["u_physics"]);
    Store::setval(store["du"], 0.0);  // du_bl is the fast physics' du
    Store::setval(dissip, 0.0);
    for (const char* n : {"wind10m_w2", "wind10m_neut_w2", "pseudotau_w2"}) Store::setval(fresh_like(n, "tau_ssi_w2"), 0.0);
    Fld& ups = store.create_like("u_physics_star", store["u_physics"]);
    atm::Fld& dA = store["da"];
    import_field(dA, da_now(false), nc);
    X_divideby_Y(ups, u_latest, dA);
    store.call("bl_imp_du", {{"outer", outer}}, {{"rdz", "rdz_fd1"}, {"dtrdz", "dtrdz_fd2"}, {"dA", "da"}, {"du_bl", "du"}});
  }
  // (du_bl is the fast physics' du here)
  {
    Fld& du = store["du"];
    X_times_Y(du, du, store["da"]);
    X_times_Y(store["dissip"], store["dissip"], store["da"]);
    if (nml_.get_logical("blayer", "fric_heating", false)) {
      // map_physics_winds of the dissipation to W3 (diss_u, diss_v)
      lfric::Field& pd = pf("dissip", FsKind::W2);
      lfric::Field& pu = pf("diss_u", FsKind::W3);
      lfric::Field& pv = pf("diss_v", FsKind::W3);
      lfric::Field& pw = pf("diss_w", FsKind::W3);
      export_field(store["dissip"], pd, nc);
      map_physics_winds_of(m, pu, pv, pw, pd);
      import_field(fresh_like("diss_u", "u_in_w3"), pu, nc);
      import_field(fresh_like("diss_v", "u_in_w3"), pv, nc);
    } else {
      fresh_like("diss_u", "u_in_w3");
      fresh_like("diss_v", "u_in_w3");
    }
  }
  // the implicit scalar solve, twice, with the surface exchange between
  for (const char* n : {"dqw", "dtl", "dqw_nt", "dtl_nt", "qw", "tl", "ct_ctq"}) fresh_like(n, "theta");
  for (const char* n : {"dqw1", "dtl1", "ct_ctq1"}) fresh(n);
  fresh_like("ftl_star", "heat_flux_bl");
  fresh_like("fqw_star", "moist_flux_bl");
  setval_X(fresh_like("ftl", "heat_flux_bl"), store["heat_flux_bl"]);
  setval_X(fresh_like("fqw", "moist_flux_bl"), store["moist_flux_bl"]);
  setval_X(fresh_like("rhokh", "rhokh_bl"), store["rhokh_bl"]);
  setval_X(fresh_like("mrn_ice", "theta"), store[mrn_n(imr_s)]);
  setval_X(fresh_like("mr_ice", "theta"), store[mrn(imr_s)]);
  if (nml_.get_logical("microphysics", "microphysics_casim", false)) {
    inc_X_plus_Y(store["mrn_ice"], store[mrn_n(imr_ci)]);
    inc_X_plus_Y(store["mr_ice"], store[mrn(imr_ci)]);
  }
  const Alias a_bl = {{"dtheta_bl", "dtheta"}};
  for (int loop = 1; loop <= 2; ++loop) {
    store.call("bl_imp", {{"loop", loop}});
    {
      // jules_imp_alg
      if (loop == 1) {
        // initialise_diags_for_jules_imp: latent_heat is a field when one of its sampled means needs it
        if (sampled("surface__latent_heat") || sampled("surface__grid_latent_heat") || sampled("surface__land_mean_latent_heat") ||
            sampled("surface__ssi_mean_latent_heat"))
          Store::setval(store.create_like("latent_heat", store["tile_temperature"]), 0.0);
        else
          store.create("latent_heat");
        optional_diagnostics(optional_jules_imp_, [&] {
          for (const char* n : {"snomlt_surf_htf", "soil_evap", "soil_surf_ht_flux"}) optional_diagnostic(std::string("surface__") + n, n, "2d");
          for (const char* n : {"surf_sw_net", "surf_radnet", "surf_lw_up", "surf_lw_down"})
            optional_diagnostic(std::string("surface__") + n, n, "tile_temperature");
        });
        fresh_like("surf_heat_flux", "tile_temperature");
        Store::setval(fresh_like("canopy_evap", "tile_temperature"), 0.0);
        fresh_like("water_extraction", "soil_temperature");
        Store::setval(fresh_like("lake_evap", "sw_down_surf"), 0.0);
      }
      store.call("jules_imp", {{"outer", outer}, {"loop", loop}});
      if (outer == m.settings.outer_iterations) write_site_at_frequency(loop == 1 ? "jules_imp_1" : "jules_imp_2");
    }
    store.call("bl_imp2", {{"outer", outer}, {"loop", loop}}, a_bl);
  }
  // bl_imp_diag_kernel for the boundary-layer perturbations (blpert_type theta_star or theta_and_moist), at every outer
  // iteration: the surface-layer scales of theta and vapour (the port outputs no diagnostics, so only for them)
  {
    const std::string bt = nml_.get_string("stochastic_physics", "blpert_type", "off");
    const bool blpert = nml_.get_string("section_choice", "stochastic_physics", "none") == "um" &&
                        (bt == "theta_star" || bt == "theta_and_moist");
    // (the implicit friction velocity, bl_imp_diag's ustar_implicit, is read by the bl_extra diagnostics)
    const bool need_ustar = nml_.get_logical("io", "write_diag", false) && nml_.get_logical("io", "use_xios_io", false);
    if (blpert || need_ustar) {
      lfric::Field& pt = pf("tau_w2_diag", FsKind::W2);
      lfric::Field& pu = pf("taux_diag", FsKind::W3);
      lfric::Field& pv = pf("tauy_diag", FsKind::W3);
      lfric::Field& pw = pf("tauz_diag", FsKind::W3);
      export_field(store["tau_w2"], pt, nc);
      map_physics_winds_of(m, pu, pv, pw, pt);
      const auto du = pu.data(), dv = pv.data();
      const auto& fs3 = pu.fs();
      Fld& tss = store.has("theta_star_surf") ? fresh("theta_star_surf") : store.create_like("theta_star_surf", store["zh"]);
      Fld& qss = store.has("qv_star_surf") ? fresh("qv_star_surf") : store.create_like("qv_star_surf", store["zh"]);
      Fld& ust = store["ustar_implicit"];
      const Fld &bt_bl = store["bt_bl"], &bq_bl = store["bq_bl"], &ftl = store["ftl"], &fqw = store["fqw"],
                &rho = store["wetrho_in_w3"], &zh = store["zh"];
      const double cp = nml_.get_real("planet", "cp"), gravity = nml_.get_real("planet", "gravity");
      const auto at = [](const Fld& f, int c) { return std::size_t(f.fs->dofmap_host(c, 0)); };
      for (int c = 0; c < store.nowned; ++c) {
        const double r = rho.r[at(rho, c)];
        const double taux_surf = du(fs3.dofmap_host(c, 0)) / r, tauy_surf = dv(fs3.dofmap_host(c, 0)) / r;
        const double ustar = std::pow(taux_surf * taux_surf + tauy_surf * tauy_surf, 1.0 / 4.0);
        ust.r[at(ust, c)] = ustar;
        const double ftl_surf = ftl.r[at(ftl, c)] / cp, fqw_surf = fqw.r[at(fqw, c)];
        const double fb_surf = gravity * (bt_bl.r[at(bt_bl, c)] * ftl_surf + bq_bl.r[at(bq_bl, c)] * fqw_surf) / r;
        if (ftl_surf > 0.0 && fb_surf > 0.0) {
          double wm = std::pow(ustar * ustar * ustar + 0.25 * zh.r[at(zh, c)] * fb_surf, 1.0 / 3.0);
          wm = std::max(0.4, wm);
          tss.r[at(tss, c)] = ftl_surf / (wm * r);
          qss.r[at(qss, c)] = std::max(0.0, fqw_surf) / (wm * r);
        } else {
          tss.r[at(tss, c)] = 0.0;
          qss.r[at(qss, c)] = 0.0;
        }
      }
    }
  }
  if (outer == m.settings.outer_iterations) {
    setval_X(store["heat_flux_bl"], store["ftl"]);
    setval_X(store["moist_flux_bl"], store["fqw"]);
  }
  // bl_imp_alg on the last outer iteration with XIOS: the 10 m wind speed, which UKCA needs with glomap_mode ukca or
  // dust_and_clim, and the diagnostics (it is also made for coupling, which the port does not have). map_physics_winds
  // on the 2D mesh takes the prime mesh's coordinates (get_coordinates), so it is the 3D mapping of the bottom layer.
  if (outer == m.settings.outer_iterations && nml_.get_logical("io", "use_xios_io", false)) {
    const std::string gm = nml_.get_string("aerosol", "glomap_mode", "climatology");
    if (gm == "ukca" || gm == "dust_and_clim" || nml_.get_logical("io", "write_diag", false)) {
      const auto [pu, pv] = winds_of_the_surface("wind10m_w2");
      Fld& u10 = store.has("u10m") ? fresh("u10m") : store.create_like("u10m", store["zh"]);
      Fld& v10 = store.has("v10m") ? fresh("v10m") : store.create_like("v10m", store["zh"]);
      Fld& ws = store["wspd10m"];
      const auto du = pu.data(), dv = pv.data();
      const auto& fs3 = pu.fs();
      for (int c = 0; c < store.nowned; ++c) {
        const std::size_t k = std::size_t(u10.fs->dofmap_host(c, 0));
        u10.r[k] = du(fs3.dofmap_host(c, 0));
        v10.r[k] = dv(fs3.dofmap_host(c, 0));
        // (setval_X, inc_X_powint_n with n = 2, X_plus_Y, inc_X_powreal_a with a = 0.5)
        const double u2 = u10.r[k] * u10.r[k], v2 = v10.r[k] * v10.r[k];
        ws.r[std::size_t(ws.fs->dofmap_host(c, 0))] = std::pow(u2 + v2, 0.5);
      }
    }
    write_site_at_frequency("bl_imp");
  }
  (void)f;
}

// map_physics_winds of a W2 field of the 2D mesh: its eastward and northward components, in the lowest layer of two W3 fields that the next call
// overwrites. (The Fortran's map on the 2D mesh takes the prime mesh's coordinates, so it is the 3D mapping of the bottom layer.)
std::pair<lfric::Field, lfric::Field> AtmPhysics::winds_of_the_surface(const std::string& name) {
  using lfric::FsKind;
  const auto pf = [&](const char* n, FsKind k) -> lfric::Field& {
    auto it = port_tmp_.find(n);
    if (it == port_tmp_.end()) it = port_tmp_.emplace(n, lfric::Field(model_.fs(k), n)).first;
    return it->second;
  };
  const atm::Fld& w = store[name];
  lfric::Field& pw2 = pf("wind10m_bottom", FsKind::W2);
  lfric::builtins::setval_c(pw2, 0.0);
  auto d = pw2.data();
  const auto& fs3 = pw2.fs();
  const int ndf = fs3.ndf();
  if (w.fs->ndf() != ndf) throw std::runtime_error("atm physics: " + name + " is not a W2 field");
  for (int c = 0; c < store.nowned; ++c)
    for (int df = 0; df < ndf; ++df) d(fs3.dofmap_host(c, df)) = w.r[std::size_t(w.fs->dofmap_host(c, df))];
  pw2.set_dirty();
  lfric::Field& pu = pf("u10m_bottom", FsKind::W3);
  lfric::Field& pv = pf("v10m_bottom", FsKind::W3);
  map_physics_winds_of(model_, pu, pv, pf("w10m_bottom", FsKind::W3), pw2);
  return {pu, pv};
}

// moisture_fluxes_alg: the mass the surface moisture flux (the first value of moist_flux_bl) adds, and the large-scale
// and convective rain and snow fluxes take away, over a time step: each flux times the bottom face's area and dt
// (compute_bottom_mass_from_flux_kernel on the owned columns), summed (sum_X).
void AtmPhysics::moisture_fluxes() {
  using namespace atm;
  using lfric::FsKind;
  Model& m = model_;
  const double dt = m.settings.dt;
  const lfric::Field da = compute_da_at_w2(m);
  const auto w2 = m.fs(FsKind::W2);
  const int B = 4;  // the bottom face of a W2 cell (reference_element B, zero-based)
  const Fld& mf = store["moist_flux_bl"];
  const lfric::Field mass(store["ls_rain"].fs, "mass"), ones(store["ls_rain"].fs, "ones");
  lfric::builtins::setval_c(ones, 1.0);
  const auto total = [&](const Fld& flux) {
    lfric::builtins::setval_c(mass, 0.0);
    auto d = mass.data();
    auto a = da.data();
    for (int c = 0; c < store.nowned; ++c)
      d(mass.fs().dofmap_host(c, 0)) = flux.r[flux.fs->dofmap_host(c, 0)] * a(w2->dofmap_host(c, B)) * dt;
    return lfric::builtins::X_innerproduct_Y(mass, ones);
  };
  const double bl_source_mass = total(mf);
  const double ls_rain_mass = total(store["ls_rain"]), ls_snow_mass = total(store["ls_snow"]);
  const double conv_rain_mass = total(store["conv_rain"]), conv_snow_mass = total(store["conv_snow"]);
  lfric::log_event("Conservation: boundary layer moisture flux in " + lfric::fortran_e(bl_source_mass, 32, 12));
  lfric::log_event("Conservation: microphysics moisture flux out " + lfric::fortran_e(ls_rain_mass + ls_snow_mass, 32, 12));
  lfric::log_event("Conservation: convective moisture flux out " + lfric::fortran_e(conv_rain_mass + conv_snow_mass, 32, 12));
}

// lake_water_correction_alg: the lake evaporation over the whole globe (summed over the cells' areas, times dt) is removed from the
// bottom soil layer of the land points whose unfrozen moisture is above the wilting point, spread by area (generate_land_frac,
// generate_moist_mask and apply_lake_correction kernels, on the owned columns).
void AtmPhysics::lake_water_correction() {
  using namespace atm;
  using lfric::FsKind;
  Model& m = model_;
  constexpr int sm_levels = 4;
  constexpr double tiny = 1.0e-20, density_h2o = 1000.0;
  const double dt = m.settings.dt;
  lfric::physics::jules_soil_mod::init_soil(nml_);
  const double dzsoil_bottom = lfric::physics::jules_soil_mod::dzsoil[sm_levels - 1];
  const int n_land_tile = lfric::physics::jules_control_init_mod::n_land_tile;
  Fld& lake_evap = store["lake_evap"];
  Fld& soil_moisture = store["soil_moisture"];
  Fld& unfrozen = store["unfrozen_soil_moisture"];
  const Fld& sat = store["soil_moist_sat"];
  const Fld& wilt = store["soil_moist_wilt"];
  const Fld& tile_fraction = store["tile_fraction"];
  const bool soilm_change_flag = sampled("soil__soilm_change_lakes");
  // (the bottom layer's moisture before the correction: multi_extract_kernel of level sm_levels)
  const auto bottom = [&](const Fld& f, int c) { return std::size_t(f.fs->dofmap_host(c, 0)) * std::size_t(f.ndata) + (sm_levels - 1); };
  std::vector<double> soilm_init(std::size_t(store.nowned), 0.0);
  if (soilm_change_flag)
    for (int c = 0; c < store.nowned; ++c) soilm_init[std::size_t(c)] = soil_moisture.r[bottom(soil_moisture, c)];
  // get_da_msl_proj: the area of the cell's top face, projected to mean sea level
  const lfric::Field& da = m.physics->da_at_w2;
  const auto ah = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), da.data());
  const bool sphere = m.meshes.prime->is_spherical();
  const double radius = nml_.get_real("extrusion", "planet_radius");
  const double ratio = radius / (radius + nml_.get_real("extrusion", "domain_height"));
  const lfric::Field evap_whole(lake_evap.fs, "evap_whole_grid_cell"), ones(lake_evap.fs, "ones"), mask(lake_evap.fs, "moist_mask"),
      land_area(lake_evap.fs, "land_area");
  lfric::builtins::setval_c(ones, 1.0);
  lfric::builtins::setval_c(evap_whole, 0.0);
  lfric::builtins::setval_c(mask, 0.0);
  lfric::builtins::setval_c(land_area, 0.0);
  auto de = evap_whole.data();
  auto dm = mask.data();
  auto dl = land_area.data();
  for (int c = 0; c < store.nowned; ++c) {
    const double top = ah(da.fs().dofmap_host(c, 4) + store.nlayers);
    const double cell_area = sphere ? top * (ratio * ratio) : top;
    const std::size_t d2 = std::size_t(lake_evap.fs->dofmap_host(c, 0));
    de(evap_whole.fs().dofmap_host(c, 0)) = lake_evap.r[d2] * cell_area;
    // generate_land_frac
    const std::size_t tb = std::size_t(tile_fraction.fs->dofmap_host(c, 0)) * std::size_t(tile_fraction.ndata);
    double land_fraction = 0.0;
    for (int n = 0; n < n_land_tile; ++n) land_fraction = land_fraction + tile_fraction.r[tb + std::size_t(n)];
    // generate_moist_mask
    const std::size_t s2 = std::size_t(sat.fs->dofmap_host(c, 0)), w2 = std::size_t(wilt.fs->dofmap_host(c, 0));
    const bool moist = land_fraction > tiny && wilt.r[w2] > tiny && unfrozen.r[bottom(unfrozen, c)] * sat.r[s2] > wilt.r[w2];
    dm(mask.fs().dofmap_host(c, 0)) = moist ? 1.0 : 0.0;
    dl(land_area.fs().dofmap_host(c, 0)) = cell_area * land_fraction;
  }
  const double global_evap_rate = lfric::builtins::X_innerproduct_Y(evap_whole, ones);
  const double global_evap_total = global_evap_rate * dt;
  const double moist_area = lfric::builtins::X_innerproduct_Y(mask, land_area);
  const double water_reduction = global_evap_total / moist_area;
  // apply_lake_correction
  for (int c = 0; c < store.nowned; ++c) {
    if (!(dm(mask.fs().dofmap_host(c, 0)) > 0.5)) continue;
    const std::size_t b = bottom(soil_moisture, c), bu = bottom(unfrozen, c);
    soil_moisture.r[b] = soil_moisture.r[b] - water_reduction;
    unfrozen.r[bu] = unfrozen.r[bu] - water_reduction / (sat.r[std::size_t(sat.fs->dofmap_host(c, 0))] * density_h2o * dzsoil_bottom);
  }
  if (nml_.get_logical("surface", "check_soilm_negatives", false)) {
    for (const Fld* f : {&soil_moisture, &unfrozen})
      for (int c = 0; c < store.nowned; ++c)
        for (int j = 0; j < f->ndata; ++j)
          if (f->r[std::size_t(f->fs->dofmap_host(c, 0)) * std::size_t(f->ndata) + std::size_t(j)] < -1.0 * tiny)
            throw std::runtime_error("lake water conservation: " + f->name + " has gone negative");
  }
  const bool write = nml_.get_logical("io", "write_diag", false) && nml_.get_logical("io", "use_xios_io", false) && model_.output;
  if (soilm_change_flag) {
    std::vector<double> change(std::size_t(store.ncells), 0.0);
    for (int c = 0; c < store.nowned; ++c)
      change[std::size_t(lake_evap.fs->dofmap_host(c, 0))] = (soil_moisture.r[bottom(soil_moisture, c)] - soilm_init[std::size_t(c)]) / dt;
    if (write) model_.output->write_columns("soil__soilm_change_lakes", change.data(), 1, store.nowned);
  }
  if (write && sampled("surface__lake_evap")) model_.output->write_columns("surface__lake_evap", lake_evap.r.data(), 1, store.nowned);
}

// sum_fluxes_alg: the energy fluxes into the model over a step, added to accumulated_fluxes: the surface sensible heat
// flux (the first value of heat_flux_bl, extracted by multi_extract_kernel on the owned columns), the net shortwave at
// the top of the atmosphere, less the outgoing shortwave and longwave there, less the downward and plus the upward
// shortwave and longwave at the surface, and the latent heat of the large-scale and convective rain (Lc) and snow (Lc + Lf).
void AtmPhysics::sum_fluxes(const lfric::Field& accumulated_fluxes) {
  using namespace atm;
  const double Lc = 2.501e6, Lf = 0.334e6;  // driver_water_constants_mod
  const double Lcf = Lc + Lf;
  const auto twod = [&](const char* name) {
    const Fld& fld = store[name];
    lfric::Field p(accumulated_fluxes.fs_ptr(), name);
    export_field(fld, p, store.ncells);
    return p;
  };
  // heat_flux_surf: ls_rain's layout, set (multi_extract_kernel) on the owned columns only
  const Fld& hfb = store["heat_flux_bl"];
  lfric::Field heat_flux_surf(accumulated_fluxes.fs_ptr(), "heat_flux_surf");
  lfric::builtins::setval_c(heat_flux_surf, 0.0);
  {
    auto d = heat_flux_surf.data();
    for (int c = 0; c < store.nowned; ++c) d(heat_flux_surf.fs().dofmap_host(c, 0)) = hfb.r[hfb.fs->dofmap_host(c, 0)];
  }
  const lfric::Field sw_direct_toa = twod("sw_direct_toa_rts"), sw_up_toa = twod("sw_up_toa_rts"), lw_up_toa = twod("lw_up_toa_rts"),
                     sw_down_surf = twod("sw_down_surf_rts"), sw_up_surf = twod("sw_up_surf_rts"),
                     lw_down_surf = twod("lw_down_surf_rts"), lw_up_surf = twod("lw_up_surf_rts"), ls_rain = twod("ls_rain"),
                     ls_snow = twod("ls_snow"), conv_rain = twod("conv_rain"), conv_snow = twod("conv_snow");
  namespace b = lfric::builtins;
  b::inc_X_plus_Y(accumulated_fluxes, heat_flux_surf);
  b::inc_X_plus_Y(accumulated_fluxes, sw_direct_toa);
  b::inc_X_minus_Y(accumulated_fluxes, sw_up_toa);
  b::inc_X_minus_Y(accumulated_fluxes, lw_up_toa);
  b::inc_X_minus_Y(accumulated_fluxes, sw_down_surf);
  b::inc_X_plus_Y(accumulated_fluxes, sw_up_surf);
  b::inc_X_minus_Y(accumulated_fluxes, lw_down_surf);
  b::inc_X_plus_Y(accumulated_fluxes, lw_up_surf);
  b::inc_X_plus_bY(accumulated_fluxes, Lc, ls_rain);
  b::inc_X_plus_bY(accumulated_fluxes, Lcf, ls_snow);
  b::inc_X_plus_bY(accumulated_fluxes, Lc, conv_rain);
  b::inc_X_plus_bY(accumulated_fluxes, Lcf, conv_snow);
}

// cld_alg after the step (the PC2 pressure forcing and initiation).
void AtmPhysics::cloud_update(const lfric::Field& theta, const lfric::Field& exner, const lfric::Field& theta_n,
                              const lfric::Field& dtheta_cld, bool b4_conv,
                              const lfric::Field* rho) {
  using namespace atm;
  using lfric::FsKind;
  Model& m = model_;
  const int nc = store.ncells;
  const double dt = m.settings.dt;
  (void)exner;
  (void)theta_n;
  // the final mixing ratios and theta as the stepper holds them (before the convection: the fast physics' own, in the store)
  if (!b4_conv) for (int i = 0; i < nummr; ++i) import_field(store[mrn(i)], m.mr[i], nc);
  if (b4_conv)
    setval_X(store.create_like("theta_state", store["theta"]), store["theta_latest"]);
  else
    import_field(store.create_like("theta_state", store["theta"]), theta, nc);
  // exner_wth: map_physics_scalars of exner (before the convection: the one already in exner_in_wth)
  if (b4_conv) {
    setval_X(store["exner_wth"], store["exner_in_wth"]);
  } else {
    if (!exner_wth_p_.is_initialised()) exner_wth_p_ = lfric::Field(m.fs(FsKind::Wtheta), "exner_wth");
    sample_w3_to_wtheta(m, exner_wth_p_, exner);
    import_field(store["exner_wth"], exner_wth_p_, nc);
  }
  if (!sections().pc2) {
    // the bimodal (bm_kernel) or Smith (smith_kernel) cloud scheme: mr_ice = mr_s (+ mr_ci with CASIM), then the kernel
    Fld& mr_ice = fresh_like("mr_ice", "theta");
    setval_X(mr_ice, store[mrn(imr_s)]);
    if (nml_.get_logical("microphysics", "microphysics_casim", false)) inc_X_plus_Y(mr_ice, store[mrn(imr_ci)]);
    for (const char* n : {"sskew_bm", "svar_bm", "svar_tb"})
      if (store.has(n)) fresh(n);
    const char* const dcld = b4_conv ? "dtheta" : "dtheta_cld";
    if (!store.has("dtheta_cld")) Store::setval(store.create_like("dtheta_cld", store["theta"]), 0.0);
    // (exner_wth: the call site's exner_in_wth, which map_physics_scalars has just set: the port's exner_wth)
    Alias al = {{"theta", "theta_state"}, {"theta_inc", dcld}, {"exner_wth", "exner_wth"}};
    if (!b4_conv) {
      import_field(store.create_like("exner_final", store["exner"]), exner, nc);
      al["exner"] = "exner_final";
    }
    store.call(nml_.get_string("cloud", "scheme") == "smith" ? "smith" : "bm", {}, al);
  } else {
  // pc2_pressure_forcing_alg
  {
    for (const char* n : {"dtheta_pc2_inc_pres", "dmv_pc2_inc_pres", "dmv_pc2_inc_pres", "dmcl_pc2_inc_pres", "dcfl_pc2_inc_pres", "dbcf_pc2_inc_pres"})
      fresh_like(n, "theta");
    for (const char* n : {"dtheta_forcing", "dmv_forcing", "dmcl_forcing"}) Store::setval(fresh_like(n, "theta"), 0.0);
    store.call("pc2_homogeneous.2", {{"dt", dt}},
               {{"theta", "theta_state"}, {"dtheta_pc2_inc", "dtheta_pc2_inc_pres"}, {"dmv_pc2_inc", "dmv_pc2_inc_pres"},
                {"dmcl_pc2_inc", "dmcl_pc2_inc_pres"}, {"dcfl_pc2_inc", "dcfl_pc2_inc_pres"}, {"dbcf_pc2_inc", "dbcf_pc2_inc_pres"}});
    inc_X_plus_Y(store[mrn(imr_v)], store["dmv_pc2_inc_pres"]);
    inc_X_plus_Y(store[mrn(imr_cl)], store["dmcl_pc2_inc_pres"]);
    inc_X_plus_Y(store["liquid_fraction"], store["dcfl_pc2_inc_pres"]);
    inc_X_plus_Y(store["bulk_fraction"], store["dbcf_pc2_inc_pres"]);
  }
  Fld& theta_updated = fresh_like("theta_updated", "theta");
  setval_X(theta_updated, store["theta_state"]);
  inc_X_plus_Y(theta_updated, store["dtheta_pc2_inc_pres"]);
  // pc2_initiation_alg
  {
    for (const char* n : {"dmv_pc2_inc", "dmcl_pc2_inc", "dmci_pc2_inc", "dms_pc2_inc", "dcfl_pc2_inc", "dcff_pc2_inc", "dbcf_pc2_inc"})
      fresh_like(n, "theta");
    const char* const dcld = b4_conv ? "dtheta" : "dtheta_cld";
    if (!store.has("dtheta_cld")) Store::setval(store.create_like("dtheta_cld", store["theta"]), 0.0);
    for (const char* n : {"sskew_bm", "svar_bm", "svar_tb"})
      if (store.has(n)) fresh(n);
    Alias al = {{"theta", "theta_updated"}, {"exner_w3", "exner"}, {"theta_n", "theta"}, {"dtheta_pc2_inc", dcld}};
    if (!b4_conv) {  // the exner the solver has just made
      import_field(store.create_like("exner_final", store["exner"]), exner, nc);
      al["exner_w3"] = "exner_final";
    }
    store.call("pc2_initiation", {}, al);
    inc_X_plus_Y(store[mrn(imr_v)], store["dmv_pc2_inc"]);
    inc_X_plus_Y(store[mrn(imr_cl)], store["dmcl_pc2_inc"]);
    inc_X_plus_Y(store[mrn(imr_ci)], store["dmci_pc2_inc"]);
    inc_X_plus_Y(store[mrn(imr_s)], store["dms_pc2_inc"]);
    inc_X_plus_Y(store["liquid_fraction"], store["dcfl_pc2_inc"]);
    inc_X_plus_Y(store["frozen_fraction"], store["dcff_pc2_inc"]);
    inc_X_plus_Y(store["bulk_fraction"], store["dbcf_pc2_inc"]);
    setval_X(store["area_fraction"], store["bulk_fraction"]);
  }
  inc_X_plus_Y(store[b4_conv ? "dtheta" : "dtheta_cld"], store["dtheta_pc2_inc_pres"]);
  }
  for (int i = 0; i < nummr; ++i)
    for (double& x : store[mrn(i)].r)
      if (x < 0.0) x = 0.0;
  if (!b4_conv) {
    export_field(store["dtheta_cld"], dtheta_cld, nc);
    for (int i = 0; i < nummr; ++i) export_field(store[mrn(i)], m.mr[i], nc);
    write_site_at_frequency("cloud");
  }
  if (m.settings.physics.write_conservation_diag) {
    // cld_alg's water budget, after the lower bound on the mixing ratios: before the convection (the fast physics'
    // own mixing ratios, with the fast physics' density) or at the end of the step
    if (b4_conv) {
      std::array<lfric::Field, nummr> mr_b4;
      for (int i = 0; i < nummr; ++i) {
        mr_b4[i] = lfric::Field(m.mr[i].fs_ptr(), "mr_b4_conv");
        export_field(store[mrn(i)], mr_b4[i], nc);
      }
      moisture_conservation(m, m.rho, mr_b4, "Before conv");
    } else {
      moisture_conservation(m, rho ? *rho : m.rho, m.mr, "After cloud");
    }
  }
  if (!b4_conv && nml_.get_logical("microphysics", "l_mcr_precfrac", false)) {
    // the prognostic precipitation fraction's checks, after the cloud update. The Fortran passes the prognostic
    // exner, which is updated only at the end of the step: the start-of-step exner, not the solver's
    store.call("lsp_precfrac_checks.2");
  }
  if (!b4_conv && nml_.get_logical("microphysics", "microphysics_casim", false)) {
    // casim_activate_alg after the cloud update: theta with the cloud increment
    Fld& th = fresh_like("theta_final", "theta");
    setval_X(th, store["theta_state"]);
    inc_X_plus_Y(th, store["dtheta_cld"]);
    casim_activate_alg(false, "theta_final");
  }
}

// casim_activate_alg: the droplet number from the liquid cloud (with a fixed CDNC, or at the start) or, with
// casim_activation 'arg', from the Abdul-Razzak and Ghan activation of the GLOMAP aerosol for the liquid cloud the
// fast physics has made; the ice number from the convective (or, at the start, the initial) ice. With
// casim_cdnc_opt 'external' the casim kernel sets the droplet number from cloud_drop_no_conc.
void AtmPhysics::casim_activate_alg(bool initialise, const std::string& theta_name) {
  using namespace atm;
  const bool arg = casim_arg_activation();
  // (casim_cdnc_opt absent from the namelist: emdi, neither 'fixed' nor 'external')
  if ((nml_.get_string("microphysics", "casim_cdnc_opt", arg ? "" : "fixed") == "fixed" && !arg) || initialise)
    store.call("casim_activate");
  if (arg && !initialise) {
    Alias al = {{"theta", theta_name}};
    // the end-of-step exner on Wtheta, as for casim_ice_act below
    if (store.has("exner_wth")) al["exner_wth"] = "exner_wth";
    store.call("casim_arg_act", {}, al);
  }
  if (sections().conv_um || initialise) {
    Alias al = {{"theta", theta_name}};
    if (initialise) al["dms_conv"] = mrn(imr_ci);
    // at the end of the step the Fortran's exner_in_wth is the one cld_alg's map_physics_scalars wrote (the
    // solver's exner on Wtheta), which the port keeps as exner_wth
    if (!initialise && store.has("exner_wth")) al["exner_wth"] = "exner_wth";
    store.call("casim_ice_act.1", {}, al);
  }
}

}  // namespace gungho_model
