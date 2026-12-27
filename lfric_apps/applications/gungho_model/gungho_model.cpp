#include "applications/gungho_model/gungho_model.hpp"
#include "applications/gungho_model/atm_physics.hpp"
#include "applications/gungho_model/gungho_model_kernels.hpp"
#include "support/kcap.hpp"
#include "applications/gungho_model/physics.hpp"
#include "applications/gungho_model/energy_correction.hpp"
#include "applications/gungho_model/column_physics.hpp"
#include "applications/gungho_model/lam.hpp"
#include "applications/gungho_model/lbc_file.hpp"
#include "applications/gungho_model/iau.hpp"
#include "applications/gungho_model/nudging.hpp"
#include "applications/gungho_model/ancil.hpp"
#include "applications/gungho_model/checkpoint.hpp"
#include "applications/gungho_model/start_dump.hpp"

#include <cmath>
#include <limits>
#include <sstream>
#include <string>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <vector>

#include "support/fortran_format.hpp"
#include "infrastructure/log.hpp"
#include "infrastructure/namelist.hpp"
#include "infrastructure/parallel.hpp"
#include "components/science/algorithms.hpp"
#include "components/science/builtins.hpp"
#include "science/gungho/dynamics.hpp"
#include "components/science/operators.hpp"

namespace gungho_model {

using namespace lfric;

namespace {

// Options the Fortran acts on and nothing in the port reads: a value other than the one the port computes stops the run here
// instead of being run as that one. (lfric_apps/OPTION_AUDIT.md lists every option; tools/option_audit.py finds them.)
void refuse_ignored_options(const NamelistFile& nml) {
  const auto refuse = [](const std::string& what) { throw std::runtime_error("gungho_model port: " + what + " is not ported"); };
  const auto on = [&](const char* group, const char* key) { return nml.get_logical(group, key, false); };
  const auto str = [&](const char* group, const char* key, const char* fallback) { return nml.get_string(group, key, fallback); };
  const bool use_physics = on("formulation", "use_physics");

  // semi_implicit_timestep_alg: alpha = 1 while the clock is spinning up
  if (on("timestepping", "spinup_alpha") && str("timestepping", "method", "") == "semi_implicit" &&
      nml.raw("timestepping", "spinup_period") && nml.get_real("timestepping", "spinup_period") > 0.0)
    refuse("spinup_alpha with a spinup_period");

  if (nml.get_logical("formulation", "use_wavedynamics", false)) {
    // wind_transport_alg: the three-component wind transport's projection back to W2
    if (on("transport", "broken_w2_projection") && !on("transport", "native_w2_wind_transport")) refuse("broken_w2_projection");
    // select_detj_at_w2 (the method of lines tests this too)
    const std::string detj = str("transport", "calculate_detj", "upwind");
    if (detj != "upwind") refuse("calculate_detj='" + detj + "'");
    // calc_dep_pts_alg: the departure points of the split (FFSL and semi-Lagrangian) schemes. ('n*3' is a repeat)
    bool split = false;
    if (nml.raw("transport", "scheme"))
      for (const std::string& v : nml.get_string_list("transport", "scheme")) split = split || v.substr(v.find('*') + 1) == "3";
    const std::string hori = str("departure_points", "horizontal_method", "ffsl");
    const std::string vert = str("departure_points", "vertical_method", "timeaverage");
    if (split && hori != "ffsl") refuse("departure_points horizontal_method='" + hori + "'");
    if (split && vert != "timeaverage") refuse("departure_points vertical_method='" + vert + "'");
  }

  const std::string init_option = str("initialization", "init_option", "analytic");
  // (the Fortran stops too)
  if (init_option == "fe_start_dump") refuse("init_option='fe_start_dump'");
  // the ancillaries of 'fixed' and 'updating' are read with a start dump or a checkpoint dump only
  const std::string ancil = str("initialization", "ancil_option", "none");
  if (use_physics && init_option == "analytic" && ancil != "none" && ancil != "idealised")
    refuse("ancil_option='" + ancil + "' with init_option='analytic'");

  // init_altitude: smoothing of the ancillary's surface altitude
  const std::string orog = str("orography", "orog_init_option", "none");
  if ((orog == "ancil" || orog == "start_dump") && nml.raw("orography", "n_orog_smooth") && nml.get_int("orography", "n_orog_smooth") > 0)
    refuse("n_orog_smooth > 0");

  if (on("formulation", "use_multires_coupling")) {
    // gungho_transport_control_alg: aerosol transport on the aerosol mesh
    if (on("multires_coupling", "coarse_aerosol_transport")) refuse("coarse_aerosol_transport");
    // setup_orography_alg: the mesh the orography is defined on, and how it is mapped to the others
    const std::string prime = str("base_mesh", "prime_mesh_name", "dynamics");
    const std::string orog_mesh = str("multires_coupling", "orography_mesh_name", prime.c_str());
    if (orog != "none" && orog_mesh != prime) refuse("orography_mesh_name='" + orog_mesh + "' (not the prime mesh)");
    // (a multigrid chain: ancil::map_surface_altitude_to_chain refuses it)
    const bool nudging_mesh = on("multires_coupling", "coarse_nudging");
    const bool aerosol_mesh = on("multires_coupling", "coarse_rad_aerosol") || on("initialization", "coarse_ozone_ancil") ||
                              on("initialization", "coarse_aerosol_ancil");
    if ((orog == "ancil" || orog == "start_dump") && (nudging_mesh || aerosol_mesh) && on("orography", "w0_multigrid_mapping"))
      refuse("w0_multigrid_mapping of the ancillary orography to the nudging or the aerosol mesh");
  }

  if (!use_physics) return;
  // the dates the physics uses are worked out for the Gregorian calendar
  const std::string calendar = str("time", "calendar_type", "gregorian");
  if (calendar != "gregorian") refuse("calendar_type='" + calendar + "' with physics");
  // mphys_alg: PC2 erosion before the UM microphysics
  if (on("cloud", "mphys_erosion") && str("section_choice", "microphysics", "none") == "um" && !on("microphysics", "microphysics_casim"))
    refuse("mphys_erosion");
  // fast_physics_alg: the Lambert-Lewis scheme in place of the chosen one in the first outer iteration
  if (on("convection", "llcs_first_outer") && str("section_choice", "convection", "none") == "um" &&
      str("convection", "cv_scheme", "none") != "lambert_lewis")
    refuse("llcs_first_outer");
  // surf_hyd (point rather than grid-box precipitation: ported, but the option is not read into jules_surface_mod)
  if (on("jules_surface", "l_point_data") && str("section_choice", "surface", "none") == "jules") refuse("l_point_data");
}

// The aerosol mesh: coarse_rad_aerosol (with aerosol 'um') and the coarse ozone and aerosol ancillaries, with what the port has of
// their options. The rest is refused, through Physics::unported.
void read_aerosol_mesh(const NamelistFile& nml, Settings& s) {
  Settings::AerosolMesh& a = s.aerosol_mesh;
  const char* mr = "multires_coupling";
  const std::string glomap = nml.get_string("aerosol", "glomap_mode", "climatology");
  const bool um = nml.get_string("section_choice", "aerosol", "none") == "um";
  a.rad = um && nml.get_logical(mr, "coarse_rad_aerosol", false);
  const bool coarse_ozone = s.ancil.on && nml.get_logical("initialization", "coarse_ozone_ancil", false);
  const bool coarse_aerosol = s.ancil.on && nml.get_logical("initialization", "coarse_aerosol_ancil", false);
  a.ancil = coarse_ozone || coarse_aerosol;
  if (!a.on()) return;
  const auto refuse = [&](const std::string& what) {
    if (s.physics.unported.empty()) s.physics.unported = "aerosol mesh: " + what;
  };
  if (!nml.get_logical("formulation", "use_multires_coupling", false)) {
    // (the Fortran then takes the files of coarse_ancil_directory but reads them on the prime mesh)
    refuse("coarse_rad_aerosol or coarse ancillaries without use_multires_coupling");
    a.rad = a.ancil = false;
    return;
  }
  a.mesh_name = nml.get_string(mr, "aerosol_mesh_name", "");
  a.recovery_order = nml.get_string(mr, "recovery_order", "");
  a.lowest_order = nml.get_logical(mr, "lowest_order_aero_flag", false);
  const std::string prime = nml.get_string("base_mesh", "prime_mesh_name", "dynamics");
  if (a.mesh_name.empty() || a.mesh_name == prime) {
    refuse("aerosol_mesh_name '" + a.mesh_name + "': a coarser mesh than the prime mesh is needed");
    a.rad = a.ancil = false;
    return;
  }
  if (a.recovery_order != "linear" && a.recovery_order != "constant") refuse("recovery_order='" + a.recovery_order + "'");
  if (nml.get_string(mr, "reconstruction", "") != "simple") refuse("reconstruction='" + nml.get_string(mr, "reconstruction", "") + "'");
  if (nml.get_string(mr, "orography_mesh_name", prime) != prime) refuse("an orography mesh other than the prime mesh");
  if (nml.get_logical(mr, "coarse_aerosol_transport", false)) refuse("coarse_aerosol_transport");
  if (nml.get_logical("boundaries", "limited_area", false)) refuse("a limited area");
  if (a.ancil) {
    a.directory = nml.get_string("files", "coarse_ancil_directory");
    // (init_ancils gives both time axes the aerosol mesh when either file is coarse, but gungho_setup_io chooses each file's directory alone)
    const bool reads_aerosol = um && (glomap == "climatology" || glomap == "dust_and_clim");
    if (!coarse_ozone || (reads_aerosol && !coarse_aerosol)) refuse("one of coarse_ozone_ancil and coarse_aerosol_ancil without the other");
  }
  if (a.rad) {
    if (glomap != "climatology" && glomap != "dust_and_clim") refuse("coarse_rad_aerosol with glomap_mode='" + glomap + "'");
    if (nml.get_logical("microphysics", "microphysics_casim", false)) refuse("coarse_rad_aerosol with CASIM");
    if (nml.get_string("convection", "cv_scheme", "gregory_rowntree") == "comorph") refuse("coarse_rad_aerosol with CoMorph");
    if (!s.physics.sample_physics_scalars) refuse("coarse_rad_aerosol with sample_physics_scalars=.false.");
  }
}

// Options that stop the run when the namelist leaves them out: the Fortran's configuration modules give an omitted enumeration, integer or
// real a missing-data value (emdi, imdi, rmdi), which no branch matches or which goes into the sums, so there is no value to fall back on.
// {group, key, when the Fortran uses it: conditions that must all hold}. (tools/option_defaults.py reads this table: it fails when a
// fallback of the port is neither the Fortran's, nor listed there as doing the same, nor required here)
struct RequiredOption {
  const char *group, *key, *when;
};
const RequiredOption required_options[] = {
    {"aerosol", "glomap_mode", "physics section_choice:aerosol=um"},
    {"aerosol", "emissions", "physics section_choice:aerosol=um aerosol:glomap_mode=ukca initialization:ancil_option=updating"},
    {"aerosol", "murk_source_scaling", "physics aerosol:murk_prognostic=.true."},
    {"aerosol", "n_radaer_step", "physics section_choice:aerosol=um aerosol:l_radaer=.true."},
    {"aerosol", "n_radaer_step", "physics aerosol:easyaerosol_sw=.true."},
    {"aerosol", "n_radaer_step", "physics aerosol:easyaerosol_lw=.true."},
    {"blayer", "bl_scheme", "physics section_choice:boundary_layer=um"},
    {"blayer", "bdy_tke", "physics section_choice:boundary_layer=um blayer:bl_scheme=HoC"},
    {"boundaries", "blend_frequency", "boundaries:limited_area=.true."},
    {"boundaries", "transport_overwrite_freq", "boundaries:limited_area=.true."},
    {"boundaries", "lbc_bal_meth", "boundaries:limited_area=.true. initialization:lbc_option=um2lfric_file"},
    {"chemistry", "chem_scheme", "physics section_choice:chemistry=um"},
    {"chemistry", "flexchem_opt", "physics section_choice:chemistry=um chemistry:chem_scheme=flexchem"},
    {"chemistry", "photol_scheme", "physics section_choice:chemistry=um chemistry:chem_scheme=strattrop"},
    {"convection", "cv_scheme", "physics section_choice:convection=um"},
    {"cosp", "n_cosp_step", "physics cosp:l_cosp=.true."},
    {"departure_points", "horizontal_limit", "dynamics"},
    {"departure_points", "horizontal_method", "dynamics"},
    {"departure_points", "vertical_method", "dynamics"},
    {"energy_correction", "encorr_usage", ""},
    {"energy_correction", "integral_method", "energy_correction:encorr_usage!=none"},
    {"external_forcing", "theta_forcing", "physics section_choice:external_forcing=.true."},
    {"external_forcing", "vapour_forcing", "physics section_choice:external_forcing=.true."},
    {"external_forcing", "wind_forcing", "physics section_choice:external_forcing=.true."},
    {"extrusion", "stretching_method", "orography:orog_init_option!=none"},
    {"iau", "iau_mode", "physics section_choice:iau=.true."},
    {"iau", "iau_ts_start", "physics section_choice:iau=.true. iau:iau_mode!=instantaneous"},
    {"iau", "iau_window_length", "physics section_choice:iau=.true. iau:iau_mode!=instantaneous"},
    {"initial_temperature", "profile_variable", "idealised:test=specified_profiles initialization:init_option=analytic"},
    {"initial_vapour", "profile_variable",
     "idealised:test=specified_profiles initialization:init_option=analytic formulation:moisture_formulation!=dry"},
    {"initialization", "init_option", ""},
    {"initialization", "ancil_option", "physics"},
    {"initialization", "init_exner_method", "physics initialization:init_option=fd_start_dump"},
    {"initialization", "lbc_option", "boundaries:limited_area=.true."},
    {"io", "diagnostic_frequency", "io:use_xios_io=.true. io:write_diag=.true."},
    {"io", "file_convention", "io:use_xios_io=.true."},
    {"jules_sea_seaice", "alpham", "physics section_choice:surface=jules"},
    {"jules_sea_seaice", "buddy_sea", "physics section_choice:surface=jules"},
    {"jules_sea_seaice", "kappai", "physics section_choice:surface=jules"},
    {"jules_surface_types", "ice", "physics section_choice:surface=jules"},
    {"microphysics", "casim_activation", "physics section_choice:microphysics=um microphysics:microphysics_casim=.true."},
    {"microphysics", "graupel_scheme", "physics section_choice:microphysics=um microphysics:microphysics_casim!=.true."},
    {"multires_coupling", "nudging_mesh_name",
     "physics formulation:use_multires_coupling=.true. section_choice:external_forcing=.true. external_forcing:theta_forcing=nudging"},
    {"multires_coupling", "nudging_mesh_name",
     "physics formulation:use_multires_coupling=.true. section_choice:external_forcing=.true. external_forcing:wind_forcing=nudging"},
    {"multires_coupling", "orography_mesh_name", "formulation:use_multires_coupling=.true."},
    {"nudging", "nudging_method", "physics section_choice:external_forcing=.true. external_forcing:theta_forcing=nudging"},
    {"nudging", "nudging_method", "physics section_choice:external_forcing=.true. external_forcing:wind_forcing=nudging"},
    {"nudging", "nudging_source", "physics section_choice:external_forcing=.true. external_forcing:theta_forcing=nudging"},
    {"nudging", "nudging_source", "physics section_choice:external_forcing=.true. external_forcing:wind_forcing=nudging"},
    {"orography", "orog_init_option", ""},
    {"orography", "orography_order", "orography:orog_init_option=ancil"},
    {"orography", "orography_order", "orography:orog_init_option=start_dump"},
    {"partitioning", "panel_decomposition", "base_mesh:prepartitioned!=.true."},
    {"partitioning", "partitioner", "base_mesh:prepartitioned!=.true."},
    {"physics", "blayer_placement", "physics section_choice:boundary_layer=um"},
    {"physics", "convection_placement", "physics section_choice:convection=um"},
    {"physics", "electric_placement", "physics section_choice:electric=um"},
    {"physics", "evap_condense_placement", "physics section_choice:cloud=evap_condense"},
    {"physics", "orographic_drag_placement", "physics section_choice:orographic_drag=um"},
    {"physics", "spectral_gwd_placement", "physics section_choice:spectral_gwd=um"},
    {"physics", "stochastic_physics_placement", "physics section_choice:stochastic_physics=um"},
    {"radiation", "cloud_representation", "physics section_choice:radiation=socrates"},
    {"radiation", "n_radstep", "physics section_choice:radiation=socrates"},
    {"radiation", "topography", "physics section_choice:radiation=socrates"},
    {"section_choice", "boundary_layer", "physics"},
    {"section_choice", "orographic_drag", "physics"},
    {"section_choice", "radiation", "physics"},
    {"section_choice", "stochastic_physics", "physics"},
    {"section_choice", "surface", "physics"},
    {"specified_surface", "surf_temp_forcing", "physics radiation:l_planet_grey_surface=.true."},
    {"specified_surface", "internal_flux_method", "physics specified_surface:surf_temp_forcing=int_flux"},
    {"stochastic_physics", "blpert_type", "physics section_choice:stochastic_physics=um"},
    {"time", "calendar", "io:use_xios_io=.true."},
    {"time", "calendar_type", "io:use_xios_io=.true."},
    {"transport", "calculate_detj", "dynamics"},
    {"transport", "dry_field_name", "dynamics"},
    {"transport", "max_vert_cfl_calc", "dynamics"},
    {"transport", "min_val_method", "dynamics"},
    {"transport", "si_outer_transport", "dynamics"},
    {"transport", "theta_variable", "dynamics"},
    {"transport", "vertical_sl_order", "dynamics"},
};

// One condition of the table: "physics", "dynamics" (use_physics, use_wavedynamics), "group:key=value" or "group:key!=value".
bool condition_holds(const NamelistFile& nml, std::string c) {
  if (c == "physics") c = "formulation:use_physics=.true.";
  if (c == "dynamics") c = "formulation:use_wavedynamics=.true.";
  const auto colon = c.find(':'), equals = c.find('=', colon);
  const bool differs = c[equals - 1] == '!';
  const std::string group = c.substr(0, colon), key = c.substr(colon + 1, equals - colon - 1 - (differs ? 1 : 0)), value = c.substr(equals + 1);
  const bool same = value == ".true." ? nml.get_logical(group, key, false) : nml.get_string(group, key, "") == value;
  return same != differs;
}

void require_set_options(const NamelistFile& nml) {
  for (const RequiredOption& o : required_options) {
    if (nml.raw(o.group, o.key)) continue;
    std::istringstream conditions(o.when);
    bool used = true;
    for (std::string c; conditions >> c;) used = used && condition_holds(nml, c);
    if (used)
      throw std::runtime_error(std::string("gungho_model: the namelist does not set ") + o.key + " in &" + o.group + " (" + nml.path() +
                               "), and the Fortran has no default for it");
  }
}

}  // namespace

Settings Settings::from_file(const std::string& path) {
  const NamelistFile nml(path);
  require_set_options(nml);
  refuse_ignored_options(nml);
  Settings s;
  s.method = nml.get_string("timestepping", "method");
  s.runge_kutta_method = nml.get_string("timestepping", "runge_kutta_method", "");
  s.dt = nml.get_real("timestepping", "dt");
  if (s.method == "semi_implicit" || s.method == "tr_bdf2") {
    s.alpha = nml.get_real("timestepping", "alpha");
    s.outer_iterations = nml.get_int("timestepping", "outer_iterations");
    if (s.method == "semi_implicit") {
      s.tau_u = nml.get_real("timestepping", "tau_u");
      s.tau_t = nml.get_real("timestepping", "tau_t");
      s.tau_r = nml.get_real("timestepping", "tau_r");
      s.inner_iterations_si = nml.get_int_list("timestepping", "inner_iterations_si");
    } else {
      s.inner_iterations_tr = nml.get_int_list("timestepping", "inner_iterations_tr");
      s.inner_iterations_bdf2 = nml.get_int_list("timestepping", "inner_iterations_bdf2");
    }
    NamelistSemiImplicitSolver& si = s.si;
    si.si_method = nml.get_string("mixed_solver", "si_method");
    si.si_preconditioner = nml.get_string("mixed_solver", "si_preconditioner");
    si.eliminate_variables = nml.get_string("mixed_solver", "eliminate_variables");
    si.si_tolerance = nml.get_real("mixed_solver", "si_tolerance");
    si.mixed_solver_a_tol = nml.get_real("mixed_solver", "mixed_solver_a_tol");
    si.reference_reset_time = nml.get_real("mixed_solver", "reference_reset_time");
    si.si_maximum_iterations = nml.get_int("mixed_solver", "si_maximum_iterations");
    si.gcrk = nml.get_int("mixed_solver", "gcrk");
    if (si.si_method == "chebyshev") {
      si.chebyshev_lmin = nml.get_real("mixed_solver", "chebyshev_lmin");
      si.chebyshev_lmax = nml.get_real("mixed_solver", "chebyshev_lmax");
    }
    si.split_w = nml.get_logical("mixed_solver", "split_w", false);
    si.monitor_convergence = nml.get_logical("mixed_solver", "monitor_convergence", false);
    si.fail_on_non_converged = nml.get_logical("mixed_solver", "fail_on_non_converged", false);
    si.guess_np1 = nml.get_logical("mixed_solver", "guess_np1", false);
    si.pressure_method = nml.get_string("helmholtz_solver", "method");
    si.pressure_preconditioner = nml.get_string("helmholtz_solver", "preconditioner");
    si.si_pressure_tolerance = nml.get_real("helmholtz_solver", "si_pressure_tolerance");
    si.si_pressure_a_tol = nml.get_real("helmholtz_solver", "si_pressure_a_tol");
    si.si_pressure_maximum_iterations = nml.get_int("helmholtz_solver", "si_pressure_maximum_iterations");
    si.pressure_monitor_convergence = nml.get_logical("helmholtz_solver", "monitor_convergence", false);
    si.pressure_fail_on_non_converged = nml.get_logical("helmholtz_solver", "fail_on_non_converged", false);
    si.normalise = nml.get_logical("helmholtz_solver", "normalise", false);
  }
  s.exner_from_eos = nml.get_logical("formulation", "exner_from_eos", false);
  s.p2theta_vert = nml.get_logical("formulation", "p2theta_vert", false);
  s.dry_static_adjust = nml.get_logical("formulation", "dry_static_adjust", false);
  s.lagged_orog = nml.get_logical("formulation", "lagged_orog", false);
  s.orog_init_option = nml.get_string("orography", "orog_init_option", "none");
  s.orography_order = nml.raw("orography", "orography_order") ? nml.get_int("orography", "orography_order") : 2;
  if (s.orog_init_option == "analytic") {
    s.orog_profile = nml.get_string("orography", "profile");
    if (s.orog_profile == "dcmip200") {
      // The configuration loader scales these by pi.
      Settings::Dcmip200& d = s.dcmip200;
      d.mountain_height = nml.get_real("orography_dcmip200_spherical", "mountain_height");
      d.radius = nml.get_real("orography_dcmip200_spherical", "radius_dec") * PI;
      d.osc_half_width = nml.get_real("orography_dcmip200_spherical", "osc_half_width_dec") * PI;
      d.lambda_centre = nml.get_real("orography_dcmip200_spherical", "lambda_centre_dec") * PI;
      d.phi_centre = nml.get_real("orography_dcmip200_spherical", "phi_centre_dec") * PI;
    } else if (s.orog_profile == "schar" || s.orog_profile == "agnesi") {
      const std::string g = "orography_" + s.orog_profile + "_cartesian";
      Settings::CartesianMountain& m = s.cart_mountain;
      m.mountain_height = nml.get_real(g, "mountain_height");
      m.half_width_x = nml.get_real(g, "half_width_x");
      m.half_width_y = nml.get_real(g, "half_width_y");
      if (s.orog_profile == "schar") m.wavelength = nml.get_real(g, "wavelength");
      m.x_centre = nml.get_real(g, "x_centre");
      m.y_centre = nml.get_real(g, "y_centre");
      m.direction = nml.get_string(g, "direction");
    } else if (s.orog_profile == "bell") {
      Settings::Bell& b = s.bell;
      const auto rad = [&](const char* key) { return nml.get_real("orography_bell_spherical", key) * PI / 180.0; };
      b.mountain_height = nml.get_real("orography_bell_spherical", "mountain_height");
      b.radius_lon = rad("radius_lon");
      b.radius_lat = rad("radius_lat");
      b.lambda_centre1 = rad("lambda_centre1");
      b.lambda_centre2 = rad("lambda_centre2");
      b.phi_centre1 = rad("phi_centre1");
      b.phi_centre2 = rad("phi_centre2");
    }
  }
  s.stretching_method = nml.get_string("extrusion", "stretching_method", "linear");
  if (s.stretching_method != "linear") s.stretching_height = nml.get_real("extrusion", "stretching_height");
  s.dlayer_on = nml.get_logical("formulation", "dlayer_on", false);
  if (s.dlayer_on) {
    s.damping_layer.dl_base = nml.get_real("damping_layer", "dl_base");
    s.damping_layer.dl_str = nml.get_real("damping_layer", "dl_str");
    s.damping_layer.dl_type = nml.get_string("damping_layer", "dl_type");
    if (s.damping_layer.dl_type != "standard" && s.damping_layer.dl_type != "latitude")
      throw std::runtime_error("gungho_model port: damping layer type '" + s.damping_layer.dl_type + "' is not ported");
  }
  s.l_multigrid = nml.get_logical("formulation", "l_multigrid", false);
  if (s.l_multigrid) {
    s.chain_mesh_tags = nml.get_string_list("multigrid", "chain_mesh_tags");
    s.multigrid_chain_nitems = nml.get_int("multigrid", "multigrid_chain_nitems");
    s.n_presmooth = nml.get_int("multigrid", "n_presmooth");
    s.n_postsmooth = nml.get_int("multigrid", "n_postsmooth");
    s.n_coarsesmooth = nml.get_int("multigrid", "n_coarsesmooth");
    s.smooth_relaxation = nml.get_real("multigrid", "smooth_relaxation");
    if (static_cast<int>(s.chain_mesh_tags.size()) < s.multigrid_chain_nitems)
      throw std::runtime_error("gungho_model: fewer chain_mesh_tags than multigrid_chain_nitems");
  }
  s.si_momentum_equation = nml.get_logical("formulation", "si_momentum_equation", false);
  s.vector_invariant = nml.get_logical("formulation", "vector_invariant", false);
  s.vorticity_in_w1 = nml.get_logical("finite_element", "vorticity_in_w1", false);
  s.use_physics = nml.get_logical("formulation", "use_physics", false);
  s.use_wavedynamics = nml.get_logical("formulation", "use_wavedynamics", false);
  if (s.use_physics) {
    Settings::Physics& ph = s.physics;
    ph.cloud = nml.get_string("section_choice", "cloud", "none");
    ph.evap_condense_placement = nml.get_string("physics", "evap_condense_placement", "fast");
    ph.sample_physics_scalars = nml.get_logical("physics", "sample_physics_scalars", false);
    ph.sample_physics_winds = nml.get_logical("physics", "sample_physics_winds", false);
    ph.sample_physics_winds_correction = nml.get_logical("physics", "sample_physics_winds_correction", false);
    ph.zero_w2v_wind = nml.get_logical("initialization", "zero_w2v_wind", false);
    // Schemes the port lacks: each must be off.
    for (const char* key : {"aerosol", "boundary_layer", "chemistry", "microphysics", "orographic_drag", "radiation",
                            "spectral_gwd", "stochastic_physics", "surface", "electric", "convection"}) {
      const std::string v = nml.get_string("section_choice", key, "none");
      const std::string k = key;
      if ((k == "boundary_layer" || k == "microphysics" || k == "convection") && v == "um") {
        ph.um_physics = true;
      } else if (k == "surface" && v == "jules") {
        ph.um_physics = true;
      } else if (k == "radiation" && v == "socrates") {
        ph.um_physics = true;
      } else if (k == "orographic_drag" && v == "um") {
        ph.um_physics = true;  // (the UM blocking and wave drag kernel, run in the columns with sub-grid orography)
      } else if (k == "aerosol" && v == "um" &&
                 (nml.get_string("aerosol", "glomap_mode", "climatology") == "dust_and_clim" ||
                  nml.get_string("aerosol", "glomap_mode", "climatology") == "ukca" ||
                  nml.get_string("aerosol", "glomap_mode", "climatology") == "climatology")) {
        // (the GLOMAP climatology, with GLOMAP-mode dust or without, or full UKCA: atm_physics.cpp slow_physics and aerosol_ukca. With
        // 'climatology' every mode comes from the ancillary; the dust, which it does not hold, stays zero and is not a tracer)
      } else if (k == "chemistry" && v == "um" &&
                 (nml.get_string("chemistry", "chem_scheme", "none") == "offline_ox" ||
                  nml.get_string("chemistry", "chem_scheme", "none") == "strattrop") &&
                 nml.get_string("aerosol", "glomap_mode", "climatology") == "ukca") {
        // (UKCA offline-oxidant or StratTrop chemistry, run inside the UKCA step: atm_physics.cpp aerosol_ukca. StratTrop is set
        // up (tracers, ancillaries) but its chemistry and photolysis are not ported: um_ukca_init stops at the first UKCA call)
      } else if (k == "chemistry" && v == "um" && nml.get_string("chemistry", "chem_scheme", "none") == "flexchem" &&
                 (nml.get_string("chemistry", "flexchem_opt", "none") == "bs1999" ||
                  nml.get_string("chemistry", "flexchem_opt", "none") == "none")) {
        // (the flexible chemistry scheme of the exoplanet configurations, Burrows and Sharp (1999) gas abundances: atm_physics.cpp flexchem_alg)
      } else if (k == "electric" && v == "um") {
        // (the UM lightning scheme: atm_physics.cpp electric_main)
      } else if (k == "spectral_gwd" && v == "um") {
        ph.um_physics = true;
      } else if (k == "stochastic_physics" && v == "um" &&
                 nml.get_string("physics", "stochastic_physics_placement", "fast") == "fast") {
        // (SPT, SKEB and the boundary-layer perturbations at the fast placement, and the random parameters:
        // stochastic_physics.cpp)
      } else if (v != "none" && ph.unported.empty()) {
        ph.unported = std::string(key) + "='" + v + "'";
        // (the section is ported: name the option of its own that is not)
        const std::string glomap = "glomap_mode='" + nml.get_string("aerosol", "glomap_mode", "climatology") + "'";
        if (v == "um" && k == "aerosol") ph.unported += " with " + glomap;
        if (v == "um" && k == "chemistry") ph.unported += " with chem_scheme='" + nml.get_string("chemistry", "chem_scheme", "none") + "', " + glomap;
        if (v == "um" && k == "stochastic_physics")
          ph.unported += " with stochastic_physics_placement='" + nml.get_string("physics", "stochastic_physics_placement", "fast") + "'";
      }
    }
    if (nml.get_logical("section_choice", "iau", false)) {
      // The incremental analysis update (iau.cpp)
      Settings::Iau& iau = s.iau;
      iau.on = true;
      iau.mode = nml.get_string("iau", "iau_mode", "instantaneous");
      iau.path = nml.get_string("files", "iau_path");
      iau.pc2 = nml.get_logical("iau", "iau_pc2", false);
      iau.wet_density = nml.get_logical("iau", "iau_wet_density", false);
      iau.tendency_ainc = nml.get_logical("iau", "iau_tendency_ainc", false);
      iau.tendency_pertinc = nml.get_logical("iau", "iau_tendency_pertinc", false);
      iau.tendency_addinf = nml.get_logical("iau", "iau_tendency_addinf", false);
      iau.tendency_bcorr = nml.get_logical("iau", "iau_tendency_bcorr", false);
      iau.use_pertinc = nml.get_logical("iau", "iau_use_pertinc", false);
      iau.use_addinf = nml.get_logical("iau", "iau_use_addinf", false);
      iau.use_bcorr = nml.get_logical("iau", "iau_use_bcorr", false);
      iau.use_level_one_temp = nml.get_logical("iau", "iau_use_level_one_temp", false);
      iau.ainc_multifile = nml.get_logical("iau", "iau_ainc_multifile", false);
      iau.surf = nml.get_logical("section_choice", "iau_surf", false);
      iau.sst = nml.get_logical("section_choice", "iau_sst", false);
      const auto path = [&](const char* key) { return nml.raw("files", key) ? nml.get_string("files", key) : std::string(); };
      iau.pert_path = path("iau_pert_path");
      iau.addinf_path = path("iau_addinf_path");
      iau.bcorr_path = path("iau_bcorr_path");
      iau.surf_path = path("iau_surf_path");
      iau.sst_path = path("iau_sst_path");
      // (the instances of the multifile namelists; the Fortran ignores one with no profile name)
      const auto files = [&](const std::string& group, std::vector<Settings::Iau::File>& out) {
        for (int n = 0; n < nml.group_count(group); ++n) {
          const lfric::NamelistFile inst = nml.instance(group, n);
          if (!inst.raw(group, "name")) continue;
          out.push_back({inst.get_string(group, "name"), inst.get_string(group, "filename"), inst.get_int(group, "start_time")});
        }
      };
      files("iau_ainc_io", iau.ainc_io);
      files("iau_addinf_io", iau.addinf_io);
      files("iau_bcorr_io", iau.bcorr_io);
      iau.ts_start = nml.raw("iau", "iau_ts_start") ? nml.get_int("iau", "iau_ts_start") : 1;
      iau.window_length = nml.raw("iau", "iau_window_length") ? nml.get_int("iau", "iau_window_length") : 0;
      const auto refuse = [&](const std::string& what) {
        if (ph.unported.empty()) ph.unported = "iau: " + what;
      };
      if (iau.mode != "instantaneous" && iau.mode != "time_window" && iau.mode != "time_mixed") refuse("iau_mode='" + iau.mode + "'");
      iau.outerloop = nml.get_logical("iau", "iau_outerloop", false);
      // A DA outer loop's caller puts the analysis increments in the collections; the Fortran reads none, so a mode that adds them over the window
      // (time_window, and the control-pert increments of time_mixed) works on unset fields and stops in its first min/max log (SIGFPE, UPSTREAM_ISSUES N45)
      if (iau.outerloop && (iau.mode == "time_window" || (iau.mode == "time_mixed" && iau.use_pertinc)))
        refuse("iau_outerloop=.true. with increments added over the window (unset fields: the Fortran stops with a floating-point exception)");
      if ((iau.ainc_multifile || iau.use_addinf || iau.use_bcorr) && !nml.get_logical("io", "multifile_io", false))
        refuse("increments read in several files without io multifile_io (the Fortran never reads them)");
      if (iau.use_pertinc && iau.pert_path.empty()) refuse("iau_use_pertinc without iau_pert_path");
      if ((iau.use_addinf && iau.addinf_path.empty()) || (iau.use_bcorr && iau.bcorr_path.empty()))
        refuse("additive inflation or bias correction without a first file (iau_addinf_path, iau_bcorr_path)");
      if ((iau.surf && iau.surf_path.empty()) || (iau.sst && iau.sst_path.empty())) refuse("iau_surf or iau_sst without its file");
      if (iau.mode != "instantaneous" && iau.ts_start != 1) refuse("iau_ts_start > 1 (the Fortran stops: UPSTREAM_ISSUES N27)");
    } else {
      for (const char* key : {"iau_sst", "iau_surf"})
        if (nml.get_logical("section_choice", key, false) && ph.unported.empty()) ph.unported = std::string(key) + "=.true. without iau";
    }
    ph.write_conservation_diag = nml.get_logical("io", "write_conservation_diag", false);
    // conservation.cpp and moisture_conservation: the budgets and the water species.
    ph.external_forcing = nml.get_logical("section_choice", "external_forcing", false);
    if (ph.external_forcing) {
      ph.theta_forcing = nml.get_string("external_forcing", "theta_forcing", "none");
      ph.wind_forcing = nml.get_string("external_forcing", "wind_forcing", "none");
      if (ph.theta_forcing != "none" && ph.theta_forcing != "held_suarez" && ph.theta_forcing != "earth_like" &&
          ph.theta_forcing != "tidally_locked_earth" && ph.theta_forcing != "shallow_hot_jupiter" &&
          ph.theta_forcing != "deep_hot_jupiter" && ph.theta_forcing != "temp_tend" && ph.theta_forcing != "nudging" &&
          ph.unported.empty())
        ph.unported = "theta_forcing='" + ph.theta_forcing + "'";
      if (ph.wind_forcing != "none" && ph.wind_forcing != "held_suarez" && ph.wind_forcing != "profile" &&
          ph.wind_forcing != "nudging" && ph.unported.empty())
        ph.unported = "wind_forcing='" + ph.wind_forcing + "'";
      if (ph.theta_forcing == "nudging" || ph.wind_forcing == "nudging") {
        // Nudging towards a reference file (nudging.cpp): theta and the wind together, as the Fortran requires
        Settings::Nudging& nd = s.nudging;
        const auto refuse = [&](const std::string& what) {
          if (ph.unported.empty()) ph.unported = "nudging: " + what;
        };
        nd.on = true;
        if (ph.theta_forcing != "nudging" || ph.wind_forcing != "nudging") refuse("only theta and the wind together");
        nd.method = nml.get_string("nudging", "nudging_method", "convolution");
        nd.source = nml.get_string("nudging", "nudging_source", "ecmwf");
        nd.relax_time_theta = nml.get_real("nudging", "nudging_relax_time_theta");
        nd.relax_time_u = nml.get_real("nudging", "nudging_relax_time_u");
        nd.relax_time_v = nml.get_real("nudging", "nudging_relax_time_v");
        nd.spinup_start = nml.get_real("nudging", "nudging_spinup_start");
        nd.spinup_end = nml.get_real("nudging", "nudging_spinup_end");
        nd.stop_time = nml.get_real("nudging", "nudging_stop_time");
        nd.level_bottom = nml.get_int("nudging", "nudging_level_bottom");
        nd.level_taper_bottom = nml.get_int("nudging", "nudging_level_taper_bottom");
        nd.level_taper_top = nml.get_int("nudging", "nudging_level_taper_top");
        nd.level_top = nml.get_int("nudging", "nudging_level_top");
        nd.min_tropopause_level = nml.get_int("nudging", "nudging_min_tropopause_level");
        nd.num_ref_data_levels = nml.get_int("nudging", "num_ref_data_levels");
        nd.directory = nml.get_string("files", "nudging_directory");
        nd.filename = nml.get_string("files", "nudging_filename");
        if (nd.method == "convolution") {
          nd.spectral_kmax = nml.get_int("nudging", "spectral_kmax");
          nd.spectral_kmin = nml.get_int("nudging", "spectral_kmin");
          nd.spectral_stencil_extent = nml.get_int("nudging", "spectral_stencil_extent");
          nd.spectral_envelope_width = nml.get_real("nudging", "spectral_envelope_width");
        }
        if (nd.method != "newtonian" && nd.method != "convolution") refuse("nudging_method='" + nd.method + "'");
        if (nd.source != "ecmwf") refuse("nudging_source='" + nd.source + "'");
        if (nd.num_ref_data_levels != 137 && nd.num_ref_data_levels != 88) refuse("num_ref_data_levels");
        const bool multires = nml.get_logical("formulation", "use_multires_coupling", false);
        nd.coarse = multires && nml.get_logical("multires_coupling", "coarse_nudging", false);
        nd.mesh_name = multires ? nml.get_string("multires_coupling", "nudging_mesh_name", "dynamics") : "dynamics";
        if (nd.coarse && nd.mesh_name == nml.get_string("base_mesh", "prime_mesh_name", "dynamics"))
          refuse("coarse_nudging with the prime mesh as the nudging mesh");
        if (!nd.coarse && nd.mesh_name != "dynamics") refuse("a nudging mesh other than the dynamics mesh");
      }
      ph.vapour_forcing_kind = nml.get_string("external_forcing", "vapour_forcing", "none");
      if (ph.vapour_forcing_kind != "none" && ph.vapour_forcing_kind != "profile" && ph.unported.empty())
        ph.unported = "vapour_forcing='" + ph.vapour_forcing_kind + "'";
      // The profile namelists: number_heights values at each of number_times
      // times (u and v for a wind).
      const auto read_forcing = [&](const std::string& group, const char* data_key, const char* data_v_key,
                                    ProfileForcing& f) {
        // (&vertadvect has no such option: its profile is given by height)
        f.coordinate = group == "vertadvect" ? "height" : nml.get_string(group, "coordinate");
        f.number_heights = nml.get_int(group, "number_heights");
        f.number_times = nml.get_int(group, "number_times");
        f.heights = nml.get_real_list(group, "heights");
        f.times = nml.get_real_list(group, "times");
        f.data = nml.get_real_list(group, data_key);
        if (data_v_key) f.data_v = nml.get_real_list(group, data_v_key);
        const std::size_t n = static_cast<std::size_t>(f.number_heights) * f.number_times;
        if (f.heights.size() < static_cast<std::size_t>(f.number_heights) ||
            f.times.size() < static_cast<std::size_t>(f.number_times) || f.data.size() < n ||
            (data_v_key && f.data_v.size() < n))
          throw std::runtime_error("&" + group + ": fewer values than number_heights x number_times");
      };
      if (ph.theta_forcing == "temp_tend") read_forcing("temp_tend_data", "profile_data", nullptr, ph.temp_tend);
      if (ph.vapour_forcing_kind == "profile") read_forcing("vapour_forcing", "profile_data", nullptr, ph.vapour_forcing);
      if (ph.wind_forcing == "profile")
        read_forcing("wind_forcing", "profile_data_u", "profile_data_v", ph.wind_forcing_profile);
      ph.geostrophic_forcing = nml.get_logical("external_forcing", "geostrophic_forcing", false);
      if (ph.geostrophic_forcing)
        read_forcing("geostrophic_forcing", "profile_data_u", "profile_data_v", ph.geostrophic);
      ph.theta_relaxation = nml.get_logical("external_forcing", "theta_relaxation", false);
      ph.vapour_relaxation = nml.get_logical("external_forcing", "vapour_relaxation", false);
      ph.wind_relaxation = nml.get_logical("external_forcing", "wind_relaxation", false);
      if (ph.theta_relaxation) {
        read_forcing("theta_relax", "profile_data", nullptr, ph.theta_relax);
        ph.theta_relax.timescale = nml.get_real("theta_relax", "timescale");
      }
      if (ph.vapour_relaxation) {
        read_forcing("vapour_relax", "profile_data", nullptr, ph.vapour_relax);
        ph.vapour_relax.timescale = nml.get_real("vapour_relax", "timescale");
        ph.vapour_relax.variable = nml.get_string("vapour_relax", "variable");
      }
      if (ph.wind_relaxation) {
        read_forcing("wind_relax", "u_profile_data", "v_profile_data", ph.wind_relax);
        ph.wind_relax.timescale = nml.get_real("wind_relax", "timescale");
      }
      ph.vertadvect_forcing = nml.get_logical("external_forcing", "vertadvect_forcing", false);
      if (ph.vertadvect_forcing) {
        read_forcing("vertadvect", "profile_data_w", nullptr, ph.vertadvect);
        ph.vertadvect.coordinate = "height";
      }
      for (const char* key : {"hs_random"})
        if (nml.get_logical("external_forcing", key, false) && ph.unported.empty())
          ph.unported = std::string(key) + "=.true.";
      // pc2_force_response only acts with the UM cloud scheme (PC2).
      if (nml.get_logical("external_forcing", "pc2_force_response", false) && ph.cloud != "none" &&
          ph.cloud != "evap_condense" && ph.cloud != "um" && ph.unported.empty())
        ph.unported = "pc2_force_response=.true. with cloud='" + ph.cloud + "'";
    }
    ph.encorr_usage = nml.get_string("energy_correction", "encorr_usage", "none");
    if (ph.encorr_usage != "none") {
      ph.encorr_reset_hours = nml.get_int("energy_correction", "reset_hours");
      // (energy_correction.cpp: the finite-difference integrals, with the UM physics' fluxes and its moist dynamics)
      if (nml.get_string("energy_correction", "integral_method", "fd") != "fd" && ph.unported.empty())
        ph.unported = "energy_correction integral_method='fe'";
      if (!ph.um_physics && ph.unported.empty()) ph.unported = "encorr_usage without the UM physics";
      if (!ph.sample_physics_scalars && ph.unported.empty()) ph.unported = "encorr_usage with sample_physics_scalars=.false.";
    }
  }
  s.lam.on = nml.get_logical("boundaries", "limited_area", false);
  if (s.lam.on) {
    Settings::Lam& l = s.lam;
    const std::string method = nml.get_string("boundaries", "lbc_method");
    l.non_periodic = nml.get_string("base_mesh", "topology", "fully_periodic") == "non_periodic";
    if (method == "onion_layer") {
      // (the rim is the blending weights' length; the boundary is solver_boundary_depth cells in from its inner edge)
      if (!l.non_periodic) throw std::runtime_error("gungho_model port: onion-layer boundaries need a non-periodic mesh");
      l.onion = true;
      // (get_real_list: the lists may have repeat counts, as 7*1.0)
      l.blending_weights = nml.get_real_list("boundaries", "blending_weights");
      l.blending_weights_w2v = nml.get_real_list("boundaries", "blending_weights_w2v");
      if (l.blending_weights.size() > 32 || l.blending_weights_w2v.size() < l.blending_weights.size())
        throw std::runtime_error("gungho_model port: blending_weights longer than 32, or blending_weights_w2v shorter");
      l.solver_boundary_depth = nml.get_int("boundaries", "solver_boundary_depth");
      l.transport_boundary_depth = nml.get_int("boundaries", "transport_boundary_depth");
      l.transport_overwrite_freq = nml.get_string("boundaries", "transport_overwrite_freq", "final");
      if (l.transport_overwrite_freq != "final" && l.transport_overwrite_freq != "split_step" &&
          l.transport_overwrite_freq != "all")
        throw std::runtime_error("gungho_model port: unknown transport_overwrite_freq " + l.transport_overwrite_freq);
    } else if (method == "coordinate_based") {
      if (l.non_periodic)
        throw std::runtime_error("gungho_model port: coordinate-based boundaries are ported on periodic meshes only");
      l.boundary_s = nml.get_int("boundaries", "boundary_s");
      l.boundary_n = nml.get_int("boundaries", "boundary_n");
      l.boundary_e = nml.get_int("boundaries", "boundary_e");
      l.boundary_w = nml.get_int("boundaries", "boundary_w");
      l.rim_width_ns = nml.get_int("boundaries", "rim_width_ns");
      l.rim_width_ew = nml.get_int("boundaries", "rim_width_ew");
      l.outer_width_ew = nml.get_int("boundaries", "outer_width_ew");
      l.inner_width_ew = nml.get_int("boundaries", "inner_width_ew");
      // (used with rim_width_ns > 0 only)
      if (l.rim_width_ns > 0 || nml.raw("boundaries", "outer_width_ns")) l.outer_width_ns = nml.get_int("boundaries", "outer_width_ns");
      if (l.rim_width_ns > 0 || nml.raw("boundaries", "inner_width_ns")) l.inner_width_ns = nml.get_int("boundaries", "inner_width_ns");
      l.edge_cells_ns = nml.get_int("boundaries", "edge_cells_ns");
      l.edge_cells_ew = nml.get_int("boundaries", "edge_cells_ew");
    } else {
      throw std::runtime_error("gungho_model port: lbc_method '" + method + "' is not ported");
    }
    l.normal_only = nml.get_logical("boundaries", "normal_only", false);
    if (!l.normal_only) throw std::runtime_error("gungho_model port: normal_only = .false. is not ported");
    l.blend_frequency = nml.get_string("boundaries", "blend_frequency", "inner");
    l.lbc_option = nml.get_string("initialization", "lbc_option", "none");
    if (l.lbc_option == "um2lfric_file") {
      // (lbc_bal_meth 'keep_rho' needs the file's rho_r2, which file_def_lbcs.xml leaves out)
      if (nml.get_string("boundaries", "lbc_bal_meth", "keep_rho") != "keep_exner_eos_lev")
        throw std::runtime_error("gungho_model port: LBCs from file are ported for lbc_bal_meth 'keep_exner_eos_lev' only");
      if (nml.get_logical("boundaries", "lbc_sort_theta", false))
        throw std::runtime_error("gungho_model port: lbc_sort_theta is not ported");
      if (nml.get_logical("aerosol", "murk_lbc", false)) throw std::runtime_error("gungho_model port: murk_lbc is not ported");
      l.casim_lbc = nml.get_logical("microphysics", "microphysics_casim", false);
      if (nml.get_logical("initialization", "regrav_interp", false))
        throw std::runtime_error("gungho_model port: regrav_interp is not ported");
      l.lbc_directory = nml.get_string("files", "lbc_directory");
      l.lbc_filename = nml.get_string("files", "lbc_filename");
      l.lbc_eos_height = nml.get_int("boundaries", "lbc_eos_height");
    } else if (l.lbc_option != "analytic") {
      throw std::runtime_error("gungho_model port: only analytic and um2lfric_file lateral boundary conditions are ported");
    }
    if (s.method == "semi_implicit") l.tau_r = nml.get_real("timestepping", "tau_r");
  }
  s.horizontal_transport_predictor = nml.get_logical("formulation", "horizontal_transport_predictor", false);
  s.horizontal_physics_predictor = nml.get_logical("formulation", "horizontal_physics_predictor", false);
  s.limit_cfl = nml.get_logical("checks", "limit_cfl", false);
  s.solver.method = nml.get_string("solver", "method");
  s.solver.preconditioner = nml.get_string("solver", "preconditioner");
  s.solver.maximum_iterations = nml.get_int("solver", "maximum_iterations");
  s.solver.tolerance = nml.get_real("solver", "tolerance");
  s.solver.monitor_convergence = nml.get_logical("solver", "monitor_convergence", false);
  s.solver.fail_on_non_converged = nml.get_logical("solver", "fail_on_non_converged", false);

  s.transport.max_vert_cfl_calc = nml.get_string("transport", "max_vert_cfl_calc", "uniform");
  s.transport.cfl_mol_3d_stab = nml.get_real("transport", "cfl_mol_3d_stab");
  if (nml.raw("transport", "cfl_mol_2d_stab")) s.transport.cfl_mol_2d_stab = nml.get_real("transport", "cfl_mol_2d_stab");
  if (nml.raw("transport", "cfl_mol_1d_stab")) s.transport.cfl_mol_1d_stab = nml.get_real("transport", "cfl_mol_1d_stab");
  s.transport.dry_field_name = nml.get_string("transport", "dry_field_name", "density");
  s.transport.si_outer_transport = nml.get_string("transport", "si_outer_transport", "none");
  s.transport.native_w2_wind_transport = nml.get_logical("transport", "native_w2_wind_transport", false);
  s.transport.vertical_sl_order = nml.get_string("transport", "vertical_sl_order", "cubic");
  s.transport.runge_kutta_method = nml.get_string("transport", "runge_kutta_method", "");
  s.transport.fv_horizontal_order = nml.get_int("transport", "fv_horizontal_order");
  s.transport.fv_vertical_order = nml.get_int("transport", "fv_vertical_order");
  s.departure_vertical_method = nml.get_string("departure_points", "vertical_method", "");
  {
    NamelistTransport& t = s.transport;
    t.field_names = nml.get_string_list("transport", "field_names");
    const auto ints = [&](const char* key) {
      std::vector<int> out;
      for (const std::string& v : nml.get_string_list("transport", key)) {
        // (a repeat 'n*value')
        const auto star = v.find('*');
        const int rep = star == std::string::npos ? 1 : std::stoi(v.substr(0, star));
        for (int r = 0; r < rep; ++r) out.push_back(std::stoi(star == std::string::npos ? v : v.substr(star + 1)));
      }
      return out;
    };
    const auto logicals = [&](const char* key) {
      std::vector<bool> out;
      for (const std::string& v : nml.get_string_list("transport", key)) {
        const auto star = v.find('*');
        const int rep = star == std::string::npos ? 1 : std::stoi(v.substr(0, star));
        const std::string val = star == std::string::npos ? v : v.substr(star + 1);
        for (int r = 0; r < rep; ++r) out.push_back(val == ".true." || val == "T");
      }
      return out;
    };
    t.scheme = ints("scheme");
    t.splitting = ints("splitting");
    t.equation_form = ints("equation_form");
    t.horizontal_monotone = ints("horizontal_monotone");
    t.vertical_monotone = ints("vertical_monotone");
    t.log_space = logicals("log_space");
    t.reversible = logicals("reversible");
    t.enforce_min_value = logicals("enforce_min_value");
    t.oned_reconstruction = nml.get_logical("transport", "oned_reconstruction", false);
    t.cheap_update = nml.get_logical("transport", "cheap_update", false);
    t.transport_ageofair = nml.get_logical("transport", "transport_ageofair", false);
    if (t.transport_ageofair) t.ageofair_reset_level = nml.get_int("transport", "ageofair_reset_level");
    t.use_density_predictor = nml.get_logical("transport", "use_density_predictor", false);
    if (t.use_density_predictor) t.cap_density_predictor = nml.get_real("transport", "cap_density_predictor");
    t.consistent_metric = nml.get_logical("transport", "consistent_metric", false);
    t.operators = nml.get_string("transport", "operators");
    t.panel_edge_treatment = nml.get_string("transport", "panel_edge_treatment");
    t.substep_transport = nml.get_string("transport", "substep_transport");
    t.calculate_detj = nml.get_string("transport", "calculate_detj");
    t.horizontal_method = ints("horizontal_method");
    t.vertical_method = ints("vertical_method");
    t.ffsl_splitting = ints("ffsl_splitting");
    t.min_val_method = nml.get_string("transport", "min_val_method", "clipping");
    t.ffsl_vertical_order = ints("ffsl_vertical_order");
    t.special_edges_monotone = ints("special_edges_monotone");
    t.vertical_monotone_order = ints("vertical_monotone_order");
    t.min_value = nml.get_real_list("transport", "min_value");
    t.ffsl_inner_order = nml.get_int("transport", "ffsl_inner_order");
    t.ffsl_outer_order = nml.get_int("transport", "ffsl_outer_order");
    t.dep_pt_stencil_extent = nml.get_int("transport", "dep_pt_stencil_extent");
    t.ffsl_unity_3d = nml.get_logical("transport", "ffsl_unity_3d", false);
    t.panel_edge_high_order = nml.get_logical("transport", "panel_edge_high_order", false);
    t.adjust_vhv_wind = nml.get_logical("transport", "adjust_vhv_wind", false);
    t.wind_mono_top = nml.get_logical("transport", "wind_mono_top", false);
    if (t.wind_mono_top) t.wind_mono_top_depth = nml.get_int("transport", "wind_mono_top_depth");
    if (nml.get_logical("formulation", "use_physics", false) &&
        nml.get_string("section_choice", "microphysics", "none") == "um") {
      if (nml.get_logical("microphysics", "microphysics_casim", false))
        t.nummr_to_transport = 6;
      else if (nml.get_string("microphysics", "graupel_scheme", "none") == "modified")
        t.nummr_to_transport = 5;
    }
    t.theta_dispersion_correction = nml.get_logical("transport", "theta_dispersion_correction", false);
    // Transport only runs with wave dynamics (lfric_atm's single-column
    // configurations set theta_variable = 'moist' with use_wavedynamics off).
    t.theta_variable = nml.get_string("transport", "theta_variable", "dry");
    if (s.use_wavedynamics && t.theta_variable != "dry" && t.theta_variable != "virtual_dry")
      throw std::runtime_error("gungho_model port: only theta_variable = 'dry' and 'virtual_dry' are ported");
    t.adjust_theta = nml.get_logical("transport", "adjust_theta", false);
    if (t.adjust_theta) t.adjust_theta_above = nml.get_real("transport", "adjust_theta_above");
    t.share_stencil_extent = nml.get_logical("departure_points", "share_stencil_extent", false);
    t.departure_horizontal_limit = nml.get_string("departure_points", "horizontal_limit", "cap");
  }

  s.rotating = nml.get_logical("formulation", "rotating", false);
  s.viscosity = nml.get_logical("mixing", "viscosity", false);
  if (s.viscosity) s.viscosity_mu = nml.get_real("mixing", "viscosity_mu");
  // (the Leonard term is part of the slow physics, with the UM boundary layer: atm_physics.cpp)
  s.smagorinsky.on = nml.get_logical("mixing", "smagorinsky", false);
  if (s.smagorinsky.on && nml.get_logical("formulation", "use_physics", false) &&
      (nml.get_string("physics", "smagorinsky_placement") == "fast" ||
       nml.get_string("physics", "smagorinsky_placement") == "outer" ||
       nml.get_string("physics", "smagorinsky_placement") == "end") &&
      nml.get_string("section_choice", "boundary_layer", "none") == "um") {
    // smagorinsky_alg at the end of fast_physics_alg ('fast') or after it in each outer iteration ('outer'), with
    // the UM boundary layer's diffusion coefficients; or at the end of the step ('end', mixing_alg)
    const std::string placement = nml.get_string("physics", "smagorinsky_placement");
    if (placement == "fast") s.smagorinsky.fast_um = true;
    else if (placement == "outer") s.smagorinsky.outer_um = true;
    else s.smagorinsky.end_um = true;
    s.smagorinsky.on = false;
    Settings::Smagorinsky& sm = s.smagorinsky;
    sm.mix_factor = nml.get_real("mixing", "mix_factor");
    sm.max_diff_factor = nml.get_real("mixing", "max_diff_factor");
    sm.conservative_diffusion = nml.get_logical("mixing", "conservative_diffusion");
    sm.density_weighted = nml.get_logical("mixing", "density_weighted");
    sm.fullstress = nml.get_logical("mixing", "fullstress", false);
    sm.use_geo = nml.get_string("mixing", "smag_l_calc") == "use_geo";
  }
  if (s.smagorinsky.on) {
    Settings::Smagorinsky& sm = s.smagorinsky;
    sm.mix_factor = nml.get_real("mixing", "mix_factor");
    sm.max_diff_factor = nml.get_real("mixing", "max_diff_factor");
    sm.conservative_diffusion = nml.get_logical("mixing", "conservative_diffusion");
    sm.density_weighted = nml.get_logical("mixing", "density_weighted");
    sm.fullstress = nml.get_logical("mixing", "fullstress", false);
    sm.use_geo = nml.get_string("mixing", "smag_l_calc") == "use_geo";
    if (!nml.get_logical("formulation", "use_physics", false))
      throw std::runtime_error("gungho_model port: Smagorinsky mixing needs use_physics (its shear is a derived field)");
    if (nml.get_string("physics", "smagorinsky_placement") != "end")
      throw std::runtime_error("gungho_model port: only smagorinsky_placement = 'end' is ported");
    if (nml.get_string("section_choice", "boundary_layer", "none") != "none")
      throw std::runtime_error("gungho_model port: Smagorinsky mixing with a boundary-layer scheme is not ported");
    if (!sm.conservative_diffusion)
      throw std::runtime_error("gungho_model port: only conservative_diffusion Smagorinsky mixing is ported");
  }
  s.shallow = nml.get_logical("formulation", "shallow", false);
  s.init_exner_bt = nml.get_logical("formulation", "init_exner_bt", false);
  s.eos_method = nml.get_string("formulation", "eos_method");
  s.moisture_formulation = nml.get_string("formulation", "moisture_formulation");
  s.moisture_in_solver = nml.get_logical("formulation", "moisture_in_solver", false);
  s.theta_moist_source = nml.get_logical("formulation", "theta_moist_source", false);
  s.solver_moisture_conservation = nml.get_logical("formulation", "solver_moisture_conservation", false);

  s.test = nml.get_string("idealised", "test");
  s.pressure_method = nml.get_string("initial_pressure", "method");
  s.wind_profile = nml.get_string("initial_wind", "profile");
  s.smp_init_wind = nml.get_logical("initial_wind", "smp_init_wind", false);
  const std::string init_option = nml.get_string("initialization", "init_option", "analytic");
  const bool use_physics = nml.get_logical("formulation", "use_physics", false);
  if (init_option == "fd_start_dump" && !use_physics)
    throw std::runtime_error("gungho_model port: init_option 'fd_start_dump' needs use_physics");
  if (init_option == "fd_start_dump" || (init_option == "checkpoint_dump" && use_physics)) {
    const std::string ancil = nml.get_string("initialization", "ancil_option", "none");
    // (with a checkpoint dump the Fortran has no fields of a start dump to take them from)
    s.ancil.from_start_dump = ancil == "start_dump" && init_option == "fd_start_dump";
    if (ancil != "none" && ancil != "fixed" && ancil != "updating" && !s.ancil.from_start_dump)
      throw std::runtime_error("gungho_model port: ancil_option '" + ancil + "' is not ported with this start");
    if (ancil == "fixed" || ancil == "updating") {
      Settings::Ancil& a = s.ancil;
      a.on = true;
      a.updating = ancil == "updating";
      a.directory = nml.get_string("files", "ancil_directory");
      a.easy_directory = nml.get_string("files", "ea_ancil_directory", "");
      for (const char* key : {"aerosols_ancil_path", "emiss_murk_ancil_path", "hydtop_ancil_path", "land_area_ancil_path",
                              "orography_mean_ancil_path", "orography_subgrid_ancil_path", "ozone_ancil_path",
                              "plant_func_ancil_path", "sea_ancil_path", "sea_ice_ancil_path", "soil_ancil_path",
                              "soil_dust_ancil_path", "soil_rough_ancil_path", "sst_ancil_path",
                              "surface_frac_ancil_path", "snow_analysis_ancil_path", "dms_conc_ocean_ancil_path", "emiss_bc_biofuel_ancil_path",
                              "emiss_bc_fossil_ancil_path", "emiss_bc_biomass_hi_ancil_path", "emiss_bc_biomass_lo_ancil_path",
                              "emiss_dms_land_ancil_path", "emiss_monoterp_ancil_path", "emiss_om_biofuel_ancil_path",
                              "emiss_om_fossil_ancil_path", "emiss_om_biomass_hi_ancil_path", "emiss_om_biomass_lo_ancil_path",
                              "emiss_so2_low_ancil_path", "emiss_so2_high_ancil_path", "emiss_bc_biomass_ancil_path", "emiss_om_biomass_ancil_path",
                              "cloud_drop_no_conc_ancil_path", "emiss_so2_nat_ancil_path", "emiss_c2h6_ancil_path",
                              "emiss_c3h8_ancil_path", "emiss_c5h8_ancil_path", "emiss_ch4_ancil_path", "emiss_co_ancil_path",
                              "emiss_hcho_ancil_path", "emiss_me2co_ancil_path", "emiss_mecho_ancil_path",
                              "emiss_meoh_ancil_path", "emiss_nh3_ancil_path", "emiss_no_ancil_path",
                              "emiss_no_aircrft_ancil_path", "albedo_vis_ancil_path", "albedo_nir_ancil_path",
                              "h2o2_limit_ancil_path", "ho2_ancil_path", "no3_ancil_path", "o3_ancil_path", "oh_ancil_path",
                              "easy_asymmetry_sw_ancil_path", "easy_absorption_sw_ancil_path", "easy_extinction_sw_ancil_path",
                              "easy_asymmetry_lw_ancil_path", "easy_absorption_lw_ancil_path", "easy_extinction_lw_ancil_path"})
        a.path[key] = nml.get_string("files", key, "");
    }
  }
  if (init_option == "analytic" && use_physics && nml.get_string("initialization", "ancil_option", "none") == "idealised") {
    s.ancil.idealised = true;
    s.ancil.directory = nml.get_string("files", "ancil_directory", "");
    s.ancil.path["gas_mmr_ancil_path"] = nml.get_string("files", "gas_mmr_ancil_path", "");
  }
  if (ancil::int_flux_from_file(nml)) {
    s.ancil.directory = nml.get_string("files", "ancil_directory", "");
    s.ancil.path["internal_flux_ancil_path"] = nml.get_string("files", "internal_flux_ancil_path", "");
  }
  if (init_option == "checkpoint_dump") {
    // init_gungho_files: the dump is a checkpoint file. (The Fortran reads it at any first step, but fills the time-varying
    // ancillaries at step 1 only)
    if (nml.get_int("time", "timestep_start") != 1 && !nml.get_logical("io", "checkpoint_read", false))
      throw std::runtime_error("gungho_model port: init_option 'checkpoint_dump' is ported for runs that start at step 1");
    s.checkpoint_dump.on = true;
    s.checkpoint_dump.path =
        nml.get_string("files", "start_dump_directory") + "/" + nml.get_string("files", "start_dump_filename");
    s.smp_init_wind = false;  // (as below: gungho_init_fields makes no analytic start)
  }
  if (init_option == "fd_start_dump" || s.orog_init_option == "start_dump")
    s.start_dump.path = nml.get_string("files", "start_dump_directory") + "/" + nml.get_string("files", "start_dump_filename") + ".nc";
  if (init_option == "fd_start_dump") {
    s.regrav_interp = nml.get_logical("initialization", "regrav_interp", false);
    Settings::StartDump& d = s.start_dump;
    d.on = true;
    d.w2h_wind = nml.get_logical("initialization", "read_w2h_wind", false);
    d.exner_method = nml.get_string("initialization", "init_exner_method", "hydrostatic");
    if (d.exner_method != "hydrostatic" && d.exner_method != "dump")
      throw std::runtime_error("gungho_model port: init_exner_method '" + d.exner_method + "' is not ported");
    // (init_exner_method 'dump': no balance is computed, and the suite leaves init_eos_height out)
    if (d.exner_method == "hydrostatic") d.eos_height = nml.get_int("initialization", "init_eos_height");
    d.sort_theta = nml.get_logical("initialization", "init_sort_theta", false);
    s.smp_init_wind = false;  // (the analytic start's wind is not used)
  }
  if (s.use_physics) read_aerosol_mesh(nml, s);
  if (s.smp_init_wind) {
    if (nml.get_string("base_mesh", "geometry", "spherical") != "planar")
      throw std::runtime_error("Sampling initial wind only implemented for planar geometry");
    if (s.wind_profile == "pw_linear") {
      const auto read_n = [&](const char* size_key, const char* key) {
        const int n = nml.get_int("initial_wind", size_key);
        std::vector<r_def> v = nml.get_real_list("initial_wind", key);
        if (static_cast<int>(v.size()) < n) throw std::runtime_error(std::string("&initial_wind: too few values of ") + key);
        v.resize(n);
        return v;
      };
      s.pw_linear.heights_uv = read_n("profile_size_uv", "profile_heights_uv");
      s.pw_linear.data_u = read_n("profile_size_uv", "profile_data_u");
      s.pw_linear.data_v = read_n("profile_size_uv", "profile_data_v");
      s.pw_linear.heights_w = read_n("profile_size_w", "profile_heights_w");
      s.pw_linear.data_w = read_n("profile_size_w", "profile_data_w");
    }
    s.wind_u = nml.get_real("initial_wind", "u0");
    s.wind_v = nml.get_real("initial_wind", "v0");
  }
  s.perturb_init = nml.get_logical("idealised", "perturb_init", false);
  if (s.perturb_init) {
    s.perturb_magnitude = nml.get_int("idealised", "perturb_magnitude");
    s.perturb_seed = nml.get_int("idealised", "perturb_seed");
    if (s.perturb_seed == 0) throw std::runtime_error("Gungho: Perturbation seed is zero");
  }
  {
    const std::string perturb = nml.get_string("initial_temperature", "perturb", "none");
    if (perturb == "random") {
      s.theta_perturb_random = true;
      s.theta_pert_size = nml.get_real("initial_temperature", "theta_pert_size");
      s.theta_pert_start = nml.get_real("initial_temperature", "theta_pert_start");
      s.theta_pert_end = nml.get_real("initial_temperature", "theta_pert_end");
    } else if (perturb != "none") {
      throw std::runtime_error("gungho_model port: initial_temperature perturb '" + perturb + "' is not ported");
    }
  }

  s.gravity = nml.get_real("planet", "gravity");
  s.cp = nml.get_real("planet", "cp");
  s.rd = nml.get_real("planet", "rd");
  s.p_zero = nml.get_real("planet", "p_zero");
  s.kappa = s.rd / s.cp;
  s.planet_radius = nml.get_real("extrusion", "planet_radius");
  const r_def scaling_factor = nml.get_real("planet", "scaling_factor");
  const r_def omega = nml.get_real("planet", "omega");

  // As in LFRic, a value the namelist leaves out keeps the missing-data marker.
  const auto real_or_missing = [&](const char* group, const char* key) {
    return nml.raw(group, key) ? nml.get_real(group, key) : RMDI;
  };
  s.gw.surface_pressure = nml.get_real("initial_pressure", "surface_pressure");
  s.gw.bvf_square = nml.get_real("initial_temperature", "bvf_square");
  s.gw.pert_centre = real_or_missing("initial_temperature", "pert_centre");
  s.gw.pert_width_scaling = real_or_missing("initial_temperature", "pert_width_scaling");
  s.gw.u0 = nml.get_real("initial_wind", "u0");
  s.gw.gravity = s.gravity;
  s.gw.cp = s.cp;
  s.gw.rd = s.rd;
  s.gw.p_zero = s.p_zero;
  s.gw.kappa = s.kappa;
  s.gw.scaling_factor = scaling_factor;
  s.gw.scaled_omega = omega * scaling_factor;
  s.gw.scaled_radius = s.planet_radius / scaling_factor;
  s.gw.rotating = s.rotating;
  s.gw.const_lapse_rate = s.test == "const_lapse_rate";
  // isot_dry_atm is isot_atm's spherical reference profile (reference_profile_mod: case(test_isot_atm, test_isot_dry_atm)),
  // with no vapour (analytic_moisture, initial_mr_kernel's cloud top-level reduction skipped); its planar branch is
  // reference_profile's default, which is not ported.
  s.gw.isothermal = s.test == "isot_atm" || s.test == "isot_dry_atm";
  s.gw.planar = nml.get_string("base_mesh", "geometry", "spherical") == "planar";
  if (s.test == "isot_dry_atm" && s.gw.planar) throw std::runtime_error("gungho_model port: isot_dry_atm is ported on spherical meshes only");
  // f_lat and f_lon: the planar mesh's nominal latitude and longitude
  // (radians, from the namelist's degrees).
  if (nml.raw("base_mesh", "f_lat_deg")) s.f_lat = nml.get_real("base_mesh", "f_lat_deg") * PI / 180.0;
  if (nml.raw("idealised", "f_lon_deg")) s.f_lon = nml.get_real("idealised", "f_lon_deg") * PI / 180.0;
  s.gw.isot_cold = s.test == "isot_cold_atm";
  s.gw.cold_bubble_x = s.test == "cold_bubble_x";
  s.gw.bryan_fritsch = s.test == "bryan_fritsch";
  s.gw.grabowski_clark = s.test == "grabowski_clark";
  s.gw.warm_bubble = s.test == "warm_bubble";
  s.gw.warm_bubble_3d = s.test == "warm_bubble_3d";
  if ((s.gw.warm_bubble || s.gw.warm_bubble_3d) && !s.gw.planar)
    throw std::runtime_error("gungho_model port: the warm bubbles are ported on planar meshes only");
  if (s.gw.grabowski_clark && !s.gw.planar) throw std::runtime_error("gungho_model port: grabowski_clark is ported on planar meshes only");
  if (s.gw.bryan_fritsch && !s.gw.planar) throw std::runtime_error("gungho_model port: bryan_fritsch is ported on planar meshes only");
  if (s.gw.cold_bubble_x && !s.gw.planar) throw std::runtime_error("gungho_model port: cold_bubble_x is ported on planar meshes only");
  if (s.gw.isot_cold && !s.gw.planar) throw std::runtime_error("gungho_model port: isot_cold_atm is ported on planar meshes only");
  if (s.gw.planar) s.gw.theta_surf = nml.get_real("initial_temperature", "theta_surf");
  if (s.test == "specified_profiles") {
    s.temp_profile_variable = nml.get_string("initial_temperature", "profile_variable", "potential");
    if (s.temp_profile_variable != "potential" && s.temp_profile_variable != "absolute")
      throw std::runtime_error("gungho_model port: unknown initial_temperature profile_variable");
    const auto read_profile = [&](const std::string& group, std::vector<r_def>& pd, std::vector<r_def>& ph) {
      const int n = nml.get_int(group, "profile_size");
      // get_real_list expands repeat counts (86*0.0)
      const auto data = nml.get_real_list(group, "profile_data");
      const auto heights = nml.get_real_list(group, "profile_heights");
      if (static_cast<int>(data.size()) < n || static_cast<int>(heights.size()) < n)
        throw std::runtime_error("specified_profiles: fewer profile values than profile_size in &" + group);
      for (int i = 0; i < n; ++i) {
        pd.push_back(data[i]);
        ph.push_back(heights[i]);
      }
    };
    read_profile("initial_temperature", s.profile_data, s.profile_heights);
    if (nml.get_string("formulation", "moisture_formulation", "dry") != "dry") {
      s.vapour_profile_variable = nml.get_string("initial_vapour", "profile_variable", "mr");
      if (s.vapour_profile_variable != "mr" && s.vapour_profile_variable != "rh")
        throw std::runtime_error("gungho_model port: unknown initial_vapour profile_variable");
      read_profile("initial_vapour", s.vapour_profile_data, s.vapour_profile_heights);
    }
  }
  if (s.gw.const_lapse_rate || s.gw.isothermal) s.gw.theta_surf = nml.get_real("initial_temperature", "theta_surf");
  s.omega = omega;
  s.gw.deep_baroclinic = s.test == "deep_baroclinic_wave";
  s.gw.baroclinic_perturbed = s.wind_profile == "deep_baroclinic_perturbed";
  s.gw.shallow = s.shallow;
  s.gw.sbr_alt = s.test == "solid_body_rotation_alt";
  if (s.gw.sbr_alt || s.wind_profile == "solid_body_rotation_alt" || s.wind_profile == "dcmip301") {
    s.gw.sbr_u0 = nml.get_real("initial_wind", "u0");
    s.gw.sbr_angle_lat = nml.get_real("initial_wind", "sbr_angle_lat");
    s.gw.sbr_angle_lon = nml.get_real("initial_wind", "sbr_angle_lon");
  }
  if (s.wind_profile == "constant_uv") {
    // On the sphere LFRic passes (u0, sbr_angle_lat, sbr_angle_lon) to the
    // wind profile, so the northward wind of 'constant_uv' is sbr_angle_lat.
    s.wind_u = nml.get_real("initial_wind", "u0");
    s.wind_v = nml.get_real("initial_wind", "sbr_angle_lat");
    // On a plane the options are (u0, v0, shear): the northward wind is v0.
    if (nml.get_string("base_mesh", "geometry", "spherical") == "planar") s.wind_v = nml.get_real("initial_wind", "v0");
  }
  return s;
}

namespace {

// ---------------------------------------------------------------------------
// Initial conditions (ports of init_gungho_prognostics_alg_mod and the
// kernels it calls). They run once, on the host.
// ---------------------------------------------------------------------------

using HostData = Kokkos::View<r_def*, Kokkos::HostSpace>;
HostData host_copy(const Field& f) { return Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), f.data()); }
void store(const Field& f, const HostData& values) {
  Kokkos::deep_copy(f.data(), values);
  f.set_dirty();
}

void bring_coordinates_up_to_date(const Coordinates& c) {
  for (const Field& chi : c.chi) ops::exchange_if_dirty(chi);
  ops::exchange_if_dirty(c.panel_id);
}

}  // namespace

// Port of get_height_fv for W3 and Wtheta (height_discontinuous_kernel):
// the height of each node above the planet's surface.
Field compute_height(Model& model, const FsKind kind) { return compute_height(model.coordinates, model.fs(kind)); }

Field compute_height(const Coordinates& c, const std::shared_ptr<const FunctionSpace>& fs) {
  const Field height(fs, "height");
  psy::invoke(init::height_discontinuous_kernel{}, height, c.chi,
              fs->mesh().is_spherical() ? init::geometry_spherical : init::geometry_planar,
              c.transform.xyz ? init::coord_system_xyz : init::coord_system_native, c.transform.scaled_radius);
  return height;
}

// Port of get_height_fv for the continuous spaces W1 and W2 (get_height_fe's
// default case: multiplicity_kernel, height_continuous_kernel); planar (the
// height is chi_3).
Field compute_height_continuous(Model& model, const FsKind kind) {
  const Coordinates& c = model.coordinates;
  const auto fs = model.fs(kind);
  if (c.transform.xyz && fs->mesh().is_spherical()) throw std::runtime_error("gungho_model port: spherical continuous heights are not ported");
  const Field height(fs, "height"), ones(fs, "ones"), nodal_multiplicity(fs, "nodal_multiplicity"),
      rmultiplicity(fs, "rmultiplicity");
  builtins::setval_c(ones, 1.0);
  builtins::setval_c(nodal_multiplicity, 0.0);
  psy::invoke(kernels::multiplicity_kernel{}, nodal_multiplicity);
  builtins::X_divideby_Y(rmultiplicity, ones, nodal_multiplicity);
  builtins::setval_c(height, 0.0);
  psy::invoke(init::height_continuous_kernel{}, height, c.chi, rmultiplicity,
              fs->mesh().is_spherical() ? init::geometry_spherical : init::geometry_planar,
              c.transform.xyz ? init::coord_system_xyz : init::coord_system_native, c.transform.scaled_radius);
  return height;
}

namespace {

void require_gravity_wave_test(const Settings& s) {
  if (s.test != "gravity_wave" && s.test != "const_lapse_rate" && s.test != "deep_baroclinic_wave" &&
      s.test != "solid_body_rotation_alt" && s.test != "isot_atm" && s.test != "isot_dry_atm" && s.test != "specified_profiles" &&
      s.test != "isot_cold_atm" && s.test != "cold_bubble_x" && s.test != "bryan_fritsch" &&
      s.test != "grabowski_clark" && s.test != "warm_bubble" && s.test != "warm_bubble_3d")
    throw std::runtime_error("gungho_model port: only the 'gravity_wave', 'const_lapse_rate' and 'deep_baroclinic_wave' idealised tests are ported, not '" +
                             s.test + "'");
}

// Port of initial_theta_code: sample the analytic potential temperature at
// the Wtheta nodes.
void init_theta_field(Model& model) {
  const Settings& s = model.settings;
  require_gravity_wave_test(s);
  const FunctionSpace& wt = model.theta.fs();
  if (s.test != "specified_profiles") {
    const Coordinates& c = model.coordinates;
    psy::invoke(init::initial_theta_kernel{c.transform, s.gw}, model.theta, c.chi, c.panel_id);
    return;
  }
  bring_coordinates_up_to_date(model.coordinates);
  if (!model.coordinates.transform.xyz && model.coordinates.transform.to_stretch)
    throw std::runtime_error("gungho_model port: stretched meshes are not ported");
  {
    // init_thermo_profile_alg: theta (and, moist, the vapour) interpolated
    // from the namelist profiles in height (profile_interp_code, extrapolating
    // with the end values); then, for an absolute-temperature or a relative-
    // humidity profile, vert_balance_code. The Exner pressure it writes is
    // overwritten by init_exner_field, which follows.
    const int ncells = wt.mesh().last_halo_cell(1);
    const Field temp_specified_field(model.theta.fs_ptr(), "temp_specified"),
        vapour_specified_field(model.theta.fs_ptr(), "vapour_specified");
    const auto interpolate = [&](const std::vector<r_def>& pd, const std::vector<r_def>& ph, const Field& out) {
      if (pd.size() == 1) {
        builtins::setval_c(out, pd[0]);
      } else {
        builtins::setval_c(out, RMDI);
        psy::invoke(init::profile_interp_kernel{pd, ph}, out, model.height_wth, true);
      }
    };
    const bool moist = s.moisture_formulation != "dry";
    interpolate(s.profile_data, s.profile_heights, temp_specified_field);
    if (moist) interpolate(s.vapour_profile_data, s.vapour_profile_heights, vapour_specified_field);
    else builtins::setval_c(vapour_specified_field, 0.0);
    // theta = temp_specified and mr_v = vapour_specified (zero when dry): what the profile_interp invokes
    // write in the Fortran before vert_balance.
    builtins::setval_X(model.theta, temp_specified_field);
    builtins::setval_X(model.mr[imr_v], vapour_specified_field);
    if (s.temp_profile_variable != "potential" || (moist && s.vapour_profile_variable != "mr")) {
      const Coordinates& c = model.coordinates;
      const int ncols = wt.mesh().last_edge_cell(), nlayers = wt.nlayers();
      init::vert_balance_kernel k{c.transform, s.gw, s.temp_profile_variable == "absolute",
                                  s.vapour_profile_variable == "rh", s.shallow, s.gravity, s.planet_radius, s.cp,
                                  s.p_zero, s.kappa, gas_constant_h2o / s.rd,
                                  lfric::View<r_def**>("dz", ncols, nlayers + 1),
                                  lfric::View<r_def**>("g_local", ncols, nlayers + 1),
                                  lfric::View<r_def**>("wt", ncols, nlayers + 1),
                                  lfric::View<r_def**>("exner_itn", ncols, nlayers + 1),
                                  lfric::View<int*>("vert_balance_failed", 1)};
      psy::invoke(k, model.theta, model.mr[imr_v], model.exner, temp_specified_field, vapour_specified_field,
                  model.height_wth, model.height_w3, c.chi, c.panel_id);
      int failed = 0;
      Kokkos::deep_copy(failed, Kokkos::subview(k.failed, 0));
      if (failed > 0)
        throw std::runtime_error("vert_balance: iteration failed at k = " + std::to_string(failed - 1));
    }
    ops::exchange_if_dirty(model.height_wth);
    const HostData height = host_copy(model.height_wth);
    const HostData theta = host_copy(model.theta);
    if (s.theta_perturb_random) {
      // random_perturb_kernel: pert(0:nlayers-1) from RANDOM_NUMBER, scaled to +-theta_pert_size, added where the
      // height lies in [start, end]. gungho_model_mod seeds RANDOM_NUMBER with perturb_seed_in + rank * 1234567,
      // where perturb_seed_in is perturb_seed with perturb_init on and 0 otherwise. The draws come in strict cell
      // order from one generator, so this stays a serial host loop.
      {
        GfortranRandom rng((s.perturb_init ? s.perturb_seed : 0) + parallel::rank() * 1234567);
        const int nl = wt.nlayers();
        std::vector<r_def> pert(nl);
        for (int cell = 0; cell < ncells; ++cell) {
          for (int k = 0; k < nl; ++k) pert[k] = rng.next();
          for (int k = 0; k < nl; ++k) pert[k] = 2.0 * s.theta_pert_size * (pert[k] - 0.5);
          for (int k = 0; k < nl; ++k) {
            const int kp = wt.dofmap_host(cell, 0) + k;
            if (height(kp) <= s.theta_pert_end && height(kp) >= s.theta_pert_start) theta(kp) = theta(kp) + pert[k];
          }
        }
      }
    }
    store(model.theta, theta);
  }
}

// Port of hydrostatic_exner_code: integrate hydrostatic balance up (or down)
// each column from the analytic pressure at its bottom (or top).
void init_exner_field(Model& model, const Field& exner_out);
void init_exner_field(Model& model) { init_exner_field(model, model.exner); }
void init_exner_field(Model& model, const Field& exner_out) {
  const Settings& s = model.settings;
  require_gravity_wave_test(s);
  if (s.pressure_method == "sampled") {
    // initial_exner_sample_kernel: the analytic Exner pressure at each W3 node.
    const Coordinates& c = model.coordinates;
    psy::invoke(init::initial_exner_sample_kernel{c.transform, s.gw}, exner_out, c.chi, c.panel_id, 0.0);
    return;
  }
  if (s.pressure_method != "balanced")
    throw std::runtime_error("gungho_model port: only the 'balanced' and 'sampled' initial pressures are ported");
  const Coordinates& c = model.coordinates;
  psy::invoke(init::hydrostatic_exner_kernel{c.transform, s.gw, s.init_exner_bt, s.shallow}, exner_out, model.theta,
              model.moist_dyn, model.height_wth, model.height_w3, c.chi, c.panel_id, s.gravity, s.p_zero, s.rd, s.cp,
              s.planet_radius);
}

// Port of sample_eos_rho_code: density from the equation of state, with
// Exner pressure and potential temperature sampled at the W3 nodes.
// Port of project_eos_rho_code followed by the inverse W3 mass matrix:
// density from the equation of state projected onto W3 with quadrature.
void init_rho_projected(Model& model) {
  const Settings& s = model.settings;
  const Coordinates& c = model.coordinates;
  const kernels::QuadratureViews& q = model.constants->quadrature();
  const Field r_rho(model.rho.fs_ptr(), "r_rho");
  builtins::setval_c(r_rho, 0.0);
  ops::check_coordinates(c);
  psy::invoke(init::project_eos_rho_kernel{c.transform}, r_rho, model.exner, model.theta, model.moist_dyn[gas_law], c.chi,
              c.panel_id, s.kappa, s.rd, s.p_zero, q);
  ops::dg_matrix_vector(model.rho, r_rho, model.constants->inverse_mass_matrix_w3());
}

void init_rho_field(Model& model) {
  const Settings& s = model.settings;
  if (s.eos_method == "projected") {
    init_rho_projected(model);
    return;
  }
  if (s.eos_method != "sampled")
    throw std::runtime_error("gungho_model port: unrecognised equation-of-state method '" + s.eos_method + "'");
  // sample_eos_rho_kernel, with a mask that is one everywhere (init_rho_field).
  const Field mask(model.rho.fs_ptr(), "mask");
  builtins::setval_c(mask, 1.0);
  psy::invoke(init::sample_eos_rho_kernel{}, model.rho, model.exner, model.theta, model.moist_dyn[gas_law], mask,
              s.kappa, s.rd, s.p_zero);
}

}  // namespace

// Port of moist_dyn_factors_alg (dry or traditional moisture): the factors
// in the gas law (1 + mr_v / epsilon) and the total mass (1 + all mixing ratios).
void moist_dyn_factors(Model& model, const std::array<Field, nummr>& mr_in);
void moist_dyn_factors(Model& model) { moist_dyn_factors(model, model.mr); }
void moist_dyn_factors(Model& model, const std::array<Field, nummr>& mr_in) {
  const Settings& s = model.settings;
  if (s.moisture_formulation == "dry") {
    for (const Field& f : model.moist_dyn) builtins::setval_c(f, 1.0);
    return;
  }
  const r_def recip_epsilon = gas_constant_h2o / s.rd;
  psy::invoke(init::moist_dyn_gas_kernel{recip_epsilon}, model.moist_dyn[gas_law], mr_in[imr_v]);
  psy::invoke(init::moist_dyn_mass_kernel{}, model.moist_dyn[total_mass], mr_in);
  builtins::setval_c(model.moist_dyn[water], 1.0);
}

namespace {

// Port of init_mr_fields: the mixing ratios (initial_mr_code: vapour from the
// analytic profile at the top of each layer, copied to the surface; no
// condensate), the moisture factors, then Exner pressure and density
// rebalanced with them.
// Port of random_perturb_field_kernel (cells to the last edge cell, in order):
// theta plus Gaussian noise of size 10**perturb_magnitude, drawn with
// gfortran's generator seeded as gungho_model_mod does (seed + rank * 1234567).
void random_perturb_field(const Field& field, const int perturb_magnitude, const int perturb_seed) {
  GfortranRandom rng(perturb_seed + parallel::rank() * 1234567);
  // 10.0_r_def**perturb_magnitude: libgcc's __powidf2 (repeated squaring, then 1/x).
  r_def scale = 1.0, base = 10.0;
  for (unsigned n = static_cast<unsigned>(perturb_magnitude < 0 ? -perturb_magnitude : perturb_magnitude); n; n >>= 1) {
    if (n & 1u) scale *= base;
    base *= base;
  }
  if (perturb_magnitude < 0) scale = 1.0 / scale;
  const HostData f = host_copy(field);
  const FunctionSpace& fs = field.fs();
  const int top_df = fs.nlayers() + fs.ndf() - 2;
  for (int cell = 0; cell < fs.mesh().last_edge_cell(); ++cell)
    for (int k = 0; k <= top_df; ++k) {
      r_def pert = rng.next();
      const r_def u = rng.next();
      pert = std::sqrt(-2.0 * std::log(1.0 - u)) * std::cos(2.0 * PI * pert);
      pert = pert * scale;
      const int i = fs.dofmap_host(cell, 0) + k;
      f(i) = f(i) + pert;
    }
  store(field, f);
  field.set_dirty();
}

void initial_mr_saturated(Model& model, const std::array<Field, nummr>& mr_out);

// initial_mr_kernel: the vapour at the top Wtheta dof of each layer, from the analytic profile of the deep baroclinic
// wave or, for the bubbles, as a fraction of saturation (Bryan-Fritsch, Robert) or from the relative-humidity bubble
// (Grabowski-Clark), with the Exner pressure averaged to the dof; no condensate; the bottom value copied from the one
// above.
void initial_mr(Model& model, const std::array<Field, nummr>& mr_out) {
  const Settings& s = model.settings;
  const Coordinates& c = model.coordinates;
  psy::invoke(init::initial_mr_kernel{c.transform, s.gw, s.physics.cloud == "um"}, model.theta, model.exner, model.rho,
              mr_out, c.chi, c.panel_id, s.p_zero, s.rd, s.kappa);
}

void init_mr_fields(Model& model) {
  const Settings& s = model.settings;
  if (s.moisture_formulation == "dry") {
    for (const Field& f : model.mr) builtins::setval_c(f, 0.0);
    moist_dyn_factors(model);
    return;
  }
  if (s.pressure_method != "balanced") throw std::runtime_error("gungho_model port: only the 'balanced' initial pressure is ported");
  if (s.gw.warm_bubble) {
    // initial_mr_kernel's default: vapour at 0.99 of saturation, then Exner
    // and rho rebalanced with the moisture (hydrostatic_exner_kernel,
    // init_rho_field).
    if (s.physics.cloud == "um") throw std::runtime_error("gungho_model port: the UM cloud scheme's moisture start is not ported");
    initial_mr_saturated(model, model.mr);
    moist_dyn_factors(model);
    init_exner_field(model);
    init_rho_field(model);
    return;
  }
  if (!s.gw.deep_baroclinic) throw std::runtime_error("gungho_model port: moist initial states are ported for the deep baroclinic wave and the warm bubble only");
  initial_mr(model, model.mr);
  if (std::getenv("LFRIC_DUMP_NP1")) {
    ops::exchange_if_dirty(model.mr[imr_v]);
    const HostData mr_v = host_copy(model.mr[imr_v]);
    std::FILE* out = std::fopen("port_mr_init.bin", "wb");
    std::fwrite(mr_v.data(), sizeof(r_def), model.theta.fs().last_dof_owned(), out);
    std::fclose(out);
  }
  moist_dyn_factors(model);
  init_exner_field(model);
  init_rho_field(model);
}

// Port of initial_mr_code (method 'balanced') for the Bryan-Fritsch test
// (vapour at 0.99 of saturation) and the Grabowski-Clark test (vapour for its
// relative-humidity bubble), at the top Wtheta dof of each cell, with
// pressure from Exner averaged to the dof (extrapolated at the model top), no
// condensate, and the bottom value copied from the one above.
void initial_mr_saturated(Model& model, const std::array<Field, nummr>& mr_out) { initial_mr(model, mr_out); }

// Port of theta_e_kernel: the wet equivalent potential temperature.
void theta_e(Model& model, const Field& theta_e_out, const Field& exner_at_wt, const r_def cpv, const r_def cpl) {
  const Settings& s = model.settings;
  psy::invoke(init::theta_e_kernel{}, theta_e_out, model.theta, exner_at_wt, model.mr[imr_v], model.mr[imr_cl], s.cp,
              cpv, cpl, s.rd, s.p_zero, gas_constant_h2o / s.rd);
}

// Port of rel_l2_error_alg (its final invoke; the two calls before it only
// compute values it overwrites): sqrt of (M d).d / (M t).t with d = f - t,
// M the Wtheta mass matrix.
r_def rel_l2_error(Model& model, const Field& field, const Field& true_field) {
  const Operator& mm = model.constants->mass_matrix(FsKind::Wtheta);
  const Field diff(field.fs_ptr(), "diff_field"), rhs(field.fs_ptr(), "rhs_field");
  builtins::X_minus_Y(diff, field, true_field);
  builtins::setval_c(rhs, 0.0);
  ops::matrix_vector(rhs, diff, mm);
  r_def err = builtins::X_innerproduct_Y(rhs, diff);
  builtins::setval_c(rhs, 0.0);
  ops::matrix_vector(rhs, true_field, mm);
  const r_def denom = builtins::X_innerproduct_Y(rhs, true_field);
  if (denom > std::numeric_limits<r_def>::epsilon()) {
    err = err / denom;
  } else {
    log_event("Cannot compute relative L2 error when the true field is zero, returning absolute L2 error instead");
  }
  return std::sqrt(err);
}

// Port of relative_humidity_kernel.
void relative_humidity(Model& model, const Field& rel_hum, const Field& exner_at_wt) {
  const Settings& s = model.settings;
  psy::invoke(init::relative_humidity_kernel{}, rel_hum, model.mr[imr_v], model.theta, exner_at_wt,
              gas_constant_h2o / s.rd, s.kappa, s.p_zero);
}

void log_iteration(const char* what, const int count, const r_def err) {
  char buf[16];
  std::snprintf(buf, sizeof buf, "%5d", count);
  log_event(std::string(what) + buf + ", Error-norm: " + fortran_e(err, 32, 24));
}

// Port of init_unsaturated_profile_alg (Grabowski-Clark): Picard iterations
// for Exner pressure and vapour so that the relative humidity is 0.2 in
// hydrostatic balance, then the bubble's moisture (init_mr_fields) and density.
void init_unsaturated_profile(Model& model) {
  log_event("Gungho: Using unsaturated profile initialisation");
  const r_def delta = 0.8, one_minus_delta = 1.0 - delta, tol_outer = 1.0e-8, tol_inner = 1.0e-6;
  const int max_outer_iterations = 20, max_inner_iterations = 3;
  const auto wt = model.theta.fs_ptr();
  const Field specified_rel_hum(wt, "specified_rel_hum"), latest_rel_hum(wt, "latest_rel_hum"),
      latest_mr_v(wt, "latest_mr_v"), exner_at_wt(wt, "exner_at_wt");
  const Field latest_exner(model.exner.fs_ptr(), "latest_exner");
  builtins::setval_c(specified_rel_hum, 0.2);
  for (const Field& f : model.mr) builtins::setval_c(f, 0.0);
  builtins::setval_c(model.mr[imr_v], 0.02);
  moist_dyn_factors(model);
  init_exner_field(model);
  for (int outer_count = 1; outer_count <= max_outer_iterations; ++outer_count) {
    moist_dyn_factors(model);
    init_exner_field(model, latest_exner);
    builtins::aX_plus_bY(model.exner, one_minus_delta, model.exner, delta, latest_exner);
    sample_w3_to_wtheta(model, exner_at_wt, model.exner);
    relative_humidity(model, latest_rel_hum, exner_at_wt);
    r_def errornorm = rel_l2_error(model, latest_rel_hum, specified_rel_hum);
    log_iteration("Outer iteration: ", outer_count, errornorm);
    if (errornorm < tol_outer) break;
    for (int inner_count = 1; inner_count <= max_inner_iterations; ++inner_count) {
      builtins::X_divideby_Y(latest_mr_v, specified_rel_hum, latest_rel_hum);
      builtins::inc_X_times_Y(latest_mr_v, model.mr[imr_v]);
      builtins::aX_plus_bY(model.mr[imr_v], one_minus_delta, model.mr[imr_v], delta, latest_mr_v);
      relative_humidity(model, latest_rel_hum, exner_at_wt);
      errornorm = rel_l2_error(model, latest_rel_hum, specified_rel_hum);
      log_iteration("Inner iteration: ", inner_count, errornorm);
      if (errornorm < tol_inner) break;
    }
    if (outer_count == max_outer_iterations)
      throw std::runtime_error("Unsaturated balance solver has not converged after " + std::to_string(outer_count) +
                               " iterations");
  }
  moist_dyn_factors(model);
  init_exner_field(model);
  initial_mr_saturated(model, model.mr);  // init_mr_fields: no rebalancing for this test
  moist_dyn_factors(model);
  init_rho_field(model);
}

// Port of init_saturated_profile_alg for the Bryan-Fritsch bubble. Dry: theta
// 300 K and Exner pressure in hydrostatic balance with it. Moist: nested
// Picard iterations for theta, Exner and vapour so that theta_e is 320 K with
// total water 0.02, saturated. Then theta is multiplied by the bubble factor
// (initial_theta_code), the moisture returned to saturation, and density
// found from the equation of state.
void init_saturated_profile(Model& model) {
  const Settings& s = model.settings;
  const bool dry = s.moisture_formulation == "dry";
  log_event("Gungho: Using saturated profile initialisation");
  const r_def delta = 0.5, one_minus_delta = 1.0 - delta, tol_outer = 1.0e-8, tol_inner = 1.0e-8;
  const int max_outer_iterations = 40, max_theta_iterations = 3, max_inner_iterations = 2;
  const auto wt = model.theta.fs_ptr();
  const Field specified_theta_e(wt, "specified_theta_e"), latest_theta_e(wt, "latest_theta_e"),
      latest_theta_d(wt, "latest_theta_d"), exner_at_wt(wt, "exner_at_wt"), mr_t(wt, "mr_t");
  const Field latest_exner(model.exner.fs_ptr(), "latest_exner");
  if (!dry && !s.theta_moist_source) throw std::runtime_error("gungho_model port: saturated profile needs theta_moist_source");
  const r_def cpv = 1850.0, cpl = 4180.0;  // heat_capacity_h2o_vapour, heat_capacity_h2o

  for (const Field& f : model.mr) builtins::setval_c(f, 0.0);
  builtins::setval_c(model.theta, 300.0);
  if (dry) {
    builtins::setval_c(mr_t, 0.0);
    builtins::setval_c(model.theta, 300.0);
  } else {
    builtins::setval_c(mr_t, 0.02);
    builtins::setval_c(specified_theta_e, 320.0);
    builtins::setval_c(model.mr[imr_v], 0.02);
    builtins::setval_c(model.theta, 320.0);
  }
  moist_dyn_factors(model);

  if (!dry) {
    std::array<Field, nummr> latest_mr;
    for (int i = 0; i < nummr; ++i) {
      latest_mr[i] = Field(wt, "latest_mr");
      builtins::setval_X(latest_mr[i], model.mr[i]);
    }
    init_exner_field(model);
    for (int outer_count = 1; outer_count <= max_outer_iterations; ++outer_count) {
      moist_dyn_factors(model);
      init_exner_field(model, latest_exner);
      builtins::aX_plus_bY(model.exner, one_minus_delta, model.exner, delta, latest_exner);
      sample_w3_to_wtheta(model, exner_at_wt, model.exner);
      theta_e(model, latest_theta_e, exner_at_wt, cpv, cpl);
      r_def errornorm = rel_l2_error(model, latest_theta_e, specified_theta_e);
      log_iteration("Outer iteration: ", outer_count, errornorm);
      if (errornorm < tol_outer) break;
      for (int theta_count = 1; theta_count <= max_theta_iterations; ++theta_count) {
        builtins::X_divideby_Y(latest_theta_d, specified_theta_e, latest_theta_e);
        builtins::inc_X_times_Y(latest_theta_d, model.theta);
        builtins::aX_plus_bY(model.theta, one_minus_delta, model.theta, delta, latest_theta_d);
        theta_e(model, latest_theta_e, exner_at_wt, cpv, cpl);
        errornorm = rel_l2_error(model, latest_theta_e, specified_theta_e);
        log_iteration("Middle iteration: ", theta_count, errornorm);
        if (errornorm < tol_inner) break;
        for (int inner_count = 1; inner_count <= max_inner_iterations; ++inner_count) {
          // init_mr_fields: no rebalancing for this test
          initial_mr_saturated(model, latest_mr);
          moist_dyn_factors(model, latest_mr);
          builtins::aX_plus_bY(model.mr[imr_v], one_minus_delta, model.mr[imr_v], delta, latest_mr[imr_v]);
          builtins::X_minus_Y(model.mr[imr_cl], mr_t, model.mr[imr_v]);
          theta_e(model, latest_theta_e, exner_at_wt, cpv, cpl);
          errornorm = rel_l2_error(model, latest_theta_e, specified_theta_e);
          log_iteration("Inner iteration: ", inner_count, errornorm);
          if (errornorm < tol_inner) break;
        }
      }
      if (outer_count == max_outer_iterations)
        throw std::runtime_error("Saturated balance solver has not converged after " + std::to_string(outer_count) +
                                 " iterations");
    }
  }
  init_exner_field(model);

  Field theta_pert(wt, "theta_pert");
  std::swap(model.theta, theta_pert);  // init_theta_field writes the bubble factor
  init_theta_field(model);
  std::swap(model.theta, theta_pert);
  builtins::inc_X_times_Y(model.theta, theta_pert);

  if (!dry) {
    initial_mr_saturated(model, model.mr);
    moist_dyn_factors(model);
    builtins::X_minus_Y(model.mr[imr_cl], mr_t, model.mr[imr_v]);
    moist_dyn_factors(model);
  }
  init_rho_field(model);
  moist_dyn_factors(model);
}

// Port of the projection branch of init_u_field (invoke
// get_u_from_projection, initial_u_code, then the mass-matrix solve) for the
// 'constant_uv' profile on the sphere: r_u = integral of (J b).u over each
// cell, then M u = r_u.
void init_u_by_projection(Model& model) {
  const Settings& s = model.settings;
  const Field r_u(model.fs(FsKind::W2), "r_u");
  builtins::setval_c(r_u, 0.0);
  const kernels::QuadratureViews& q = model.constants->quadrature();
  const FunctionSpace& fs = r_u.fs();
  const bool planar = !fs.mesh().is_spherical();
  if (planar && s.wind_profile != "constant_uv" && s.wind_profile != "none")
    throw std::runtime_error("gungho_model port: on a plane only the constant_uv wind is ported");
  init::initial_u_kernel kernel;
  kernel.transform = model.coordinates.transform;
  kernel.u_east = s.wind_u;
  kernel.u_north = s.wind_v;
  kernel.baroclinic = s.wind_profile == "deep_baroclinic_steady" || s.wind_profile == "deep_baroclinic_perturbed";
  kernel.sbr_alt = s.wind_profile == "solid_body_rotation_alt";
  kernel.dcmip301 = s.wind_profile == "dcmip301";
  kernel.planar = planar;
  kernel.gw = s.gw;
  ops::check_coordinates(model.coordinates);
  psy::invoke(kernel, r_u, model.coordinates.chi, model.coordinates.panel_id, 0.0, 0.0, 0.0, q);
  ops::enforce_bc(r_u);
  mass_matrix_solver_alg(*model.constants, s.solver, model.u, r_u);
}

// ---------------------------------------------------------------------------
// Constants of the dynamical core (ports of parts of dycore_constants_mod)
// ---------------------------------------------------------------------------

}  // namespace

const Field& get_geopotential(Model& model) {
  if (!model.geopotential.is_initialised()) {
    const Settings& s = model.settings;
    model.geopotential = Field(model.fs(FsKind::W3), "geopotential");
    ops::compute_geopotential(model.geopotential, model.height_w3, s.gravity, s.gw.scaled_radius, s.shallow);
  }
  return model.geopotential;
}

const Operator& get_coriolis(Model& model) {
  if (!model.coriolis.is_initialised()) {
    const auto w2 = model.fs(FsKind::W2);
    model.coriolis = Operator(w2, w2, "coriolis");
    ops::compute_coriolis_matrix(model.coriolis, model.coordinates, model.settings.gw.scaled_omega, model.settings.f_lat,
                                 model.constants->quadrature());
  }
  return model.coriolis;
}

// ---------------------------------------------------------------------------
// Explicit Runge-Kutta time stepping (port of rk_alg_timestep_mod)
// ---------------------------------------------------------------------------

Bundle clone_bundle(const Bundle& x) {
  Bundle out;
  for (int i = 0; i < bundle_size; ++i) out[i] = Field(x[i].fs_ptr());
  return out;
}

namespace {

class RkTimestep : public TimestepMethod {
 public:
  explicit RkTimestep(Model& model) {
    const std::string& method = model.settings.runge_kutta_method;
    // Port of get_rk_timestepping_weights.
    if (method == "forward_euler") {
      ak_ = {{1.0}};
    } else if (method == "ssp2") {
      ak_ = {{1.0, 0.0}, {0.5, 0.5}};
    } else if (method == "ssp3") {
      ak_ = {{1.0, 0.0, 0.0}, {0.25, 0.25, 0.0}, {1.0 / 6.0, 1.0 / 6.0, 2.0 / 3.0}};
    } else if (method == "ssp4") {
      ak_ = {{0.5, 0.0, 0.0, 0.0},
             {0.5, 0.5, 0.0, 0.0},
             {1.0 / 6.0, 1.0 / 6.0, 1.0 / 6.0, 0.0 / 6.0},
             {1.0 / 6.0, 1.0 / 6.0, 1.0 / 6.0, 3.0 / 6.0}};
    } else {
      throw std::runtime_error("gungho_model port: Runge-Kutta method '" + method + "' is not ported");
    }
    state_[igh_u] = Field(model.u.fs_ptr());
    state_[igh_t] = Field(model.theta.fs_ptr());
    state_[igh_d] = Field(model.rho.fs_ptr());
    state_[igh_p] = Field(model.exner.fs_ptr());
    state_n_ = clone_bundle(state_);
    rhs_ = clone_bundle(state_);
    inc_ = clone_bundle(state_);
    for (std::size_t stage = 0; stage < ak_.size(); ++stage) rhs_prediction_.push_back(clone_bundle(state_));
    log_event("rk_alg: initialised timestepping algorithm");
  }

  void step(Model& model) override {
    const Settings& s = model.settings;
    FemConstants& c = *model.constants;
    const kernels::QuadratureViews& qr = c.quadrature();
    const QuadratureFace qrf(2, 2);  // element order + 2 points in each direction
    const Field& geopotential = get_geopotential(model);
    const int num_rk_stage = static_cast<int>(ak_.size());

    builtins::setval_X(state_[igh_u], model.u);
    builtins::setval_X(state_[igh_t], model.theta);
    builtins::setval_X(state_[igh_d], model.rho);
    builtins::setval_X(state_[igh_p], model.exner);
    for (int i = 0; i < bundle_size; ++i) builtins::setval_X(state_n_[i], state_[i]);

    for (int stage = 0; stage < num_rk_stage; ++stage) {
      log_event("  Start of stage " + std::to_string(stage + 1));
      const Bundle& prediction = rhs_prediction_[stage];
      gungho_transport_control_alg(model, prediction, state_, state_[igh_u], state_[igh_u], Stepper::rk);
      if (s.rotating) ops::matrix_vector(prediction[igh_u], state_[igh_u], get_coriolis(model));

      const ops::ThermodynamicState thermo{state_[igh_p], state_[igh_t], model.moist_dyn[gas_law],
                                           model.moist_dyn[total_mass]};
      // Debugging aid: LFRIC_DUMP_RK=1 writes the first stage's fields as raw
      // binary, to compare with the same dump from the Fortran.
      static int stage_count = 0;
      ++stage_count;
      const bool dumping = stage_count == 1 && std::getenv("LFRIC_DUMP_RK") != nullptr;
      const auto dump = [&](const char* name, const Field& f) {
        if (!dumping) return;
        std::FILE* out = std::fopen((std::string(name) + ".bin").c_str(), "wb");
        std::fwrite(f.data().data(), sizeof(r_def), f.data().extent(0), out);
        std::fclose(out);
      };
      if (dumping) {
        const Field bd(prediction[igh_u].fs_ptr());
        builtins::setval_c(bd, 0.0);
        ops::pressure_gradient_bd(bd, thermo, s.cp, qrf);
        dump("dbg_bd", bd);
      }
      ops::pressure_gradient_bd(prediction[igh_u], thermo, s.cp, qrf);
      ops::hydrostatic(prediction[igh_u], thermo, geopotential, s.cp, qr);
      ops::enforce_bc(prediction[igh_u]);
      dump("dbg_pred", prediction[igh_u]);

      // The Fortran adds this stage's tendency once for every earlier stage,
      // with that stage's weight; it does not use the earlier tendencies
      // themselves (JOURNAL.md, Finding 9).
      for (const Field& f : rhs_) builtins::setval_c(f, 0.0);
      for (int stages = 0; stages <= stage; ++stages)
        for (int i = 0; i < bundle_size; ++i) builtins::aX_plus_Y(rhs_[i], ak_[stage][stages], prediction[i], rhs_[i]);

      // Finite-volume operators: theta and density tendencies are pointwise
      // already; only the wind needs its mass matrix inverted.
      builtins::setval_X(inc_[igh_t], rhs_[igh_t]);
      mass_matrix_solver_alg(c, s.solver, inc_[igh_u], rhs_[igh_u]);
      dump("dbg_rhsu", rhs_[igh_u]);
      dump("dbg_incu", inc_[igh_u]);
      builtins::setval_X(inc_[igh_d], rhs_[igh_d]);
      builtins::setval_c(inc_[igh_p], 0.0);
      for (int i = 0; i < bundle_size; ++i) builtins::aX_plus_Y(state_[i], s.dt, inc_[i], state_n_[i]);

      ops::project_eos_pressure(state_[igh_p], state_[igh_d], state_[igh_t], model.moist_dyn[gas_law],
                                model.coordinates, c.inverse_mass_matrix_w3(), qr, s.rd, s.p_zero, s.kappa);

      dump("dbg_stateu", state_[igh_u]);
      dump("dbg_statep", state_[igh_p]);
      log_field_minmax(LogLevel::Info, "theta_inc", inc_[igh_t]);
      log_field_minmax(LogLevel::Info, "u_inc", inc_[igh_u]);
      log_field_minmax(LogLevel::Info, "rho_inc", inc_[igh_d]);
      log_field_minmax(LogLevel::Info, "exner_inc", inc_[igh_p]);
    }

    builtins::setval_X(model.u, state_[igh_u]);
    builtins::setval_X(model.theta, state_[igh_t]);
    builtins::setval_X(model.rho, state_[igh_d]);
    builtins::setval_X(model.exner, state_[igh_p]);
  }

 private:
  std::vector<std::vector<r_def>> ak_;
  Bundle state_, state_n_, rhs_, inc_;
  std::vector<Bundle> rhs_prediction_;
};

}  // namespace

// ---------------------------------------------------------------------------
// Driver
// ---------------------------------------------------------------------------

namespace {

// Port of dcmip200_orography_spherical: the height of the DCMIP 2.0.0
// mountain at a longitude and latitude.
// Port of bell_orography_spherical: two bell-shaped mountains. Integer powers
// as gfortran -Og evaluates them (x^6 = x^2 x^4).
r_def bell_orography(const Settings::Bell& b, const r_def lon, const r_def lat) {
  const r_def c = b.radius_lon * std::pow(-std::log(0.1), -1.0 / 2.0);
  const r_def d = b.radius_lat * std::pow(-std::log(0.1), -1.0 / 6.0);
  const r_def d1 = (lon + PI) - b.lambda_centre1, l1 = std::min(d1, 2.0 * PI);
  const r_def d2 = (lon + PI) - b.lambda_centre2, l2 = std::min(d2, 2.0 * PI);
  const r_def a1 = l1 / c, a2 = (lat - b.phi_centre1) / d, a3 = l2 / c, a4 = (lat - b.phi_centre2) / d;
  const auto pow6 = [](const r_def x) {
    const r_def x2 = x * x;
    return x2 * (x2 * x2);
  };
  if (a1 < PI && a2 < PI) return b.mountain_height * std::exp(-(a1 * a1) - pow6(a2));
  if (a3 < PI && a4 < PI) return b.mountain_height * std::exp(-(a3 * a3) - pow6(a4));
  return 0.0;
}

r_def dcmip200_orography(const Settings::Dcmip200& d, const r_def lon, const r_def lat) {
  const r_def dist = std::acos(std::sin(lat) * std::sin(d.phi_centre) +
                               std::cos(lat) * std::cos(d.phi_centre) * std::cos(lon - d.lambda_centre));
  const r_def arg1 = PI * dist / d.radius;
  const r_def arg2 = PI * dist / d.osc_half_width;
  if (arg1 < PI) return 0.5 * d.mountain_height * (1.0 + std::cos(arg1)) * std::pow(std::cos(arg2), 2);
  return 0.0;
}

// Port of setup_orography_alg and assign_orography_field for analytic
// orography in native coordinates (analytic_orography_spherical_native):
// each coordinate point keeps its alpha and beta and has its height moved so
// the bottom of the mesh follows the surface.
// Ports of schar_orography_cartesian and agnesi_orography_cartesian, with
// coord_transform_cart_biperiodic: the distance from the mountain's centre
// folded into the biperiodic domain.
r_def cartesian_orography(const Settings& s, const LocalMesh& lm, const r_def x, const r_def y) {
  const Settings::CartesianMountain& m = s.cart_mountain;
  const r_def lx = (lm.domain_max_x - lm.domain_min_x) / 2.0, ly = (lm.domain_max_y - lm.domain_min_y) / 2.0;
  const r_def xcen = x - m.x_centre, ycen = y - m.y_centre;
  const r_def xp = lx - std::fabs(lx - std::fabs(xcen)), yp = ly - std::fabs(ly - std::fabs(ycen));
  r_def a1 = 0.0, a2 = 0.0;
  if (s.orog_profile == "schar") {
    if (m.direction == "x") {
      a1 = xp / m.half_width_x;
      a2 = PI * xp / m.wavelength;
    } else if (m.direction == "y") {
      a1 = yp / m.half_width_y;
      a2 = PI * yp / m.wavelength;
    } else {  // xy
      const r_def ax = xp / m.half_width_x, ay = yp / m.half_width_y;
      a1 = std::sqrt(ax * ax + ay * ay);
      a2 = PI * std::sqrt(xp * xp + yp * yp) / m.wavelength;
    }
    const r_def c = std::cos(a2);
    return m.mountain_height * std::exp(-(a1 * a1)) * (c * c);
  }
  if (m.direction == "x") a1 = xp / m.half_width_x;
  else a2 = yp / m.half_width_y;
  return m.mountain_height / (1.0 + (0.0 + a1 * a1 + a2 * a2));  // sum(chisurf_arg**2)
}

void assign_analytic_orography(const Settings& s, const Config& config, const Coordinates& coords) {
  const bool cartesian = s.orog_profile == "schar" || s.orog_profile == "agnesi";
  if (s.orog_profile != "dcmip200" && s.orog_profile != "bell" && !cartesian)
    throw std::runtime_error("gungho_model port: orography profile '" + s.orog_profile + "' is not ported");
  const bool planar = !coords.chi[0].fs().mesh().is_spherical();
  if (cartesian != planar)
    throw std::runtime_error("gungho_model port: orography profile '" + s.orog_profile + "' does not fit this mesh");
  if (coords.transform.xyz && !planar)
    throw std::runtime_error("gungho_model port: orography is ported for native coordinates only");
  if (coords.transform.to_stretch) throw std::runtime_error("gungho_model port: orography on a stretched mesh is not ported");
  const FunctionSpace& fs = coords.chi[0].fs();
  const FunctionSpace& pid_fs = coords.panel_id.fs();
  const auto host = [](const Field& f) {
    auto h = Kokkos::create_mirror_view(f.data());
    Kokkos::deep_copy(h, f.data());
    return h;
  };
  const auto chi_1 = host(coords.chi[0]), chi_2 = host(coords.chi[1]);
  // The heights are read from a copy: on the host create_mirror_view returns
  // the field's own memory, and Wtheta dofs shared between layers would be
  // moved twice.
  const auto chi_3 = host(coords.chi[2]);
  const Kokkos::View<r_def*, Kokkos::HostSpace> chi_3_in("chi_3_in", chi_3.extent(0));
  Kokkos::deep_copy(chi_3_in, chi_3);
  const auto panel = host(coords.panel_id);
  // The domain's base is the planet's radius (0 on a plane); its depth the
  // domain height. (analytic_orography_cartesian adds the zero surface back.)
  const r_def domain_surface = planar ? 0.0 : config.extrusion.planet_radius;
  const LocalMesh& lm = coords.chi[0].fs().mesh().local_mesh();
  const r_def domain_depth = config.extrusion.domain_height;
  const bool linear = s.stretching_method == "linear";
  const int nlayers = fs.nlayers(), ndf = fs.ndf();
  for (int cell = 0; cell < fs.ncell(); ++cell) {
    const int ipanel = static_cast<int>(panel(pid_fs.dofmap_host(cell, 0)));
    for (int df = 0; df < ndf; ++df)
      for (int k = 0; k < nlayers; ++k) {
        const int dfk = fs.dofmap_host(cell, df) + k;
        // As the Fortran: chi2llr is given the radius as its height, so it
        // adds the planet's radius twice. Only the angles are used.
        r_def surface_height;
        if (planar) {
          surface_height = cartesian_orography(s, lm, chi_1(dfk), chi_2(dfk));
        } else {
          r_def lon, lat, dummy_radius;
          kernels::chi2llr(coords.transform, chi_1(dfk), chi_2(dfk), chi_3_in(dfk) + domain_surface, ipanel, lon, lat,
                           dummy_radius);
          surface_height =
              s.orog_profile == "bell" ? bell_orography(s.bell, lon, lat) : dcmip200_orography(s.dcmip200, lon, lat);
        }
        const r_def eta = (chi_3_in(dfk) - 0.0) / (domain_depth - 0.0);  // z2eta_linear
        if (linear) {
          chi_3(dfk) = eta * domain_depth + (1.0 - eta) * surface_height;  // eta2z_linear
        } else {  // eta2z_smooth
          r_def eta_c = s.stretching_height / domain_depth;
          if (eta_c > 1.0) eta_c = 1.0;
          chi_3(dfk) = eta < eta_c ? eta * domain_depth + std::pow(1.0 - eta / eta_c, 2) * surface_height
                                   : eta * domain_depth;
        }
      }
  }
  Kokkos::deep_copy(coords.chi[2].data(), chi_3);
}

}  // namespace

// nudging.cpp: the analytic orography on the nudging mesh (setup_orography_alg gives every mesh of the file its own)
void assign_analytic_orography_to(const Model& model, const Coordinates& coords) {
  assign_analytic_orography(model.settings, model.config, coords);
}

void initialise(const std::string& /*program_name*/, Model& model) {
  const Settings& s = model.settings;
  model.timestep = model.config.time.timestep_start - 1;  // the clock before the run's first step (a restart's checkpoint step)
  model.k_h = model.config.finite_element.element_order_h;
  model.k_v = model.config.finite_element.element_order_v;
  if (model.k_h > 1 || model.k_v > 1) throw std::runtime_error("gungho_model port: element orders above 1 are not ported");
  if (s.moisture_formulation != "dry" && s.moisture_formulation != "traditional")
    throw std::runtime_error("gungho_model port: only dry and 'traditional' moisture are ported");
  if (s.wind_profile != "none" && s.wind_profile != "constant_uv" && s.wind_profile != "deep_baroclinic_steady" &&
      s.wind_profile != "deep_baroclinic_perturbed" && s.wind_profile != "solid_body_rotation_alt" &&
      s.wind_profile != "dcmip301" && !(s.wind_profile == "pw_linear" && s.smp_init_wind))
    throw std::runtime_error("gungho_model port: only the initial wind profiles 'none', 'constant_uv', "
                             "'deep_baroclinic_steady', 'deep_baroclinic_perturbed', 'solid_body_rotation_alt', 'dcmip301' and (sampled) 'pw_linear' are ported");
  if (s.method != "no_timestepping" && s.method != "rk" && s.method != "semi_implicit" && s.method != "tr_bdf2")
    throw std::runtime_error("gungho_model port: timestepping method '" + s.method + "' is not ported");

  // Port of get_required_stencil_depth for the prime mesh: FFSL (or
  // semi-Lagrangian) horizontal transport needs halos as deep as its
  // departure points can reach, plus its reconstruction and edge treatment.
  int stencil_depth = 2;
  {
    const NamelistTransport& t = s.transport;
    if (t.operators == "fv") stencil_depth = std::max(stencil_depth, t.fv_horizontal_order / 2);
    bool any_horz_dep_pts = false;
    for (std::size_t i = 0; i < t.field_names.size() && i < t.scheme.size() && i < t.horizontal_method.size(); ++i)
      if (t.scheme[i] == 2 || (t.scheme[i] == 3 && (t.horizontal_method[i] == 2 || t.horizontal_method[i] == 3)))
        any_horz_dep_pts = true;
    if (any_horz_dep_pts) {
      const int special_edge_pts = t.panel_edge_treatment == "special_edges" && t.panel_edge_high_order ? 1 : 0;
      const int sl_depth = t.dep_pt_stencil_extent + std::max(t.ffsl_inner_order, t.ffsl_outer_order) + special_edge_pts;
      if (t.panel_edge_treatment == "remapping")
        throw std::runtime_error("gungho_model port: remapping panel edges are not ported");
      stencil_depth = std::max(stencil_depth, sl_depth);
    }
  }
  // get_required_stencil_depth: spectral nudging's stencil on the nudging mesh (the prime mesh without coarse nudging; a coarse
  // nudging mesh gets it when nudging_initialise creates it)
  if (s.nudging.on && s.nudging.method == "convolution" && !s.nudging.coarse) stencil_depth = std::max(stencil_depth, s.nudging.spectral_stencil_extent);
  {
    // base_mesh_names: the prime mesh, the multigrid chain's (all its tags) and the multi-resolution coupling's
    const NamelistFile nml(model.config_path);
    std::vector<std::string>& names = model.config.partitioning.mapped_meshes;
    const auto add = [&](const std::string& n) {
      if (!n.empty() && std::find(names.begin(), names.end(), n) == names.end()) names.push_back(n);
    };
    names.clear();
    add(model.config.base_mesh.prime_mesh_name);
    if (s.l_multigrid)
      for (const std::string& n : s.chain_mesh_tags) add(n);
    if (nml.get_logical("formulation", "use_multires_coupling", false))
      for (const std::string& n : nml.get_string_list("multires_coupling", "multires_coupling_mesh_tags")) add(n);
  }
  model.meshes = init_mesh(model.config, stencil_depth);
  model.coordinates = init_fem(model.config, model.meshes, model.spaces);
  // The coarser meshes of the multigrid chain.
  if (s.l_multigrid) {
    if (s.chain_mesh_tags.front() != model.config.base_mesh.prime_mesh_name)
      throw std::runtime_error("gungho_model port: the multigrid chain must start at the prime mesh");
    const Mesh* finer = model.meshes.prime.get();
    for (int i = 1; i < s.multigrid_chain_nitems; ++i) {
      auto level = std::make_unique<MeshLevel>();
      // get_required_stencil_depth: only the prime mesh needs transport's deep
      // halos; the other meshes of the chain get depth 2, which changes their
      // local cell order and so the order of sums over halo cells.
      level->meshes = init_mesh(model.config, 2, s.chain_mesh_tags[i]);
      level->coordinates = init_fem(model.config, level->meshes, model.spaces, false);
      level->map_to_finer = init_mesh_map(model.config, *level->meshes.prime, *finer);
      finer = level->meshes.prime.get();
      model.coarse_levels.push_back(std::move(level));
    }
  }

  // The nudging mesh of coarse nudging (get_required_stencil_depth: depth 2, the spectral stencil's extent for the spectral method), with
  // its coordinates: made here as the Fortran makes every mesh of the multires coupling, since the I/O context needs its domains
  if (s.nudging.on && s.nudging.coarse && s.nudging.mesh_name != model.config.base_mesh.prime_mesh_name) {
    model.nudging_level = std::make_unique<MeshLevel>();
    model.nudging_level->meshes = init_mesh(model.config, std::max(2, s.nudging.method == "convolution" ? s.nudging.spectral_stencil_extent : 0),
                                            s.nudging.mesh_name);
    model.nudging_level->coordinates = init_fem(model.config, model.nudging_level->meshes, model.spaces, false);
  }

  // The aerosol mesh (coarse_rad_aerosol, coarse_*_ancil), likewise: depth 2, as get_required_stencil_depth gives every mesh that is
  // not transported on. In the Fortran it is the multigrid chain's mesh object when the chain holds it; here it is one of its own. When it is
  // the nudging mesh too it has that one's depth (one mesh in the Fortran): with generate_inner_halos the order of the owned cells follows the
  // depth, and the two share the XIOS domains.
  if (s.aerosol_mesh.on()) {
    const int depth = model.nudging_level && s.nudging.mesh_name == s.aerosol_mesh.mesh_name ? model.nudging_level->meshes.prime->halo_depth() : 2;
    model.aerosol_level = std::make_unique<MeshLevel>();
    model.aerosol_level->meshes = init_mesh(model.config, depth, s.aerosol_mesh.mesh_name);
    model.aerosol_level->coordinates = init_fem(model.config, model.aerosol_level->meshes, model.spaces, false);
    model.aerosol_level->map_to_finer = init_mesh_map(model.config, *model.aerosol_level->meshes.prime, *model.meshes.prime);
    // The meshes are partitioned so that the fine cells under an owned coarse cell are owned by the same rank (enforce_constraints): make sure,
    // for a mesh that is not in multires_coupling_mesh_tags or comes from a partitioned file.
    const auto cells = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), model.aerosol_level->map_to_finer.cell_map);
    const int owned = model.meshes.prime->last_edge_cell();
    for (int c = 0; c < model.aerosol_level->meshes.prime->last_edge_cell(); ++c)
      for (int x = 0; x < model.aerosol_level->map_to_finer.ncpc_x; ++x)
        for (int y = 0; y < model.aerosol_level->map_to_finer.ncpc_y; ++y)
          if (cells(c, x, y) < 0 || cells(c, x, y) >= owned)
            throw std::runtime_error("gungho_model port: on this number of ranks the aerosol mesh's partition does not line up with the prime mesh's");
  }

  // init_io: the I/O context, closed before any input is read.
  initialise_io(model);

  // Orography: a flat surface or an analytic mountain. The surface altitude
  // field is only read from ancillary files, so here it is zero.
  const bool orography = s.orog_init_option == "analytic";
  const bool ancil_orography = s.orography_from_file();  // (the ancillary's or the start dump's surface altitude)
  if (!orography && !ancil_orography && s.orog_init_option != "none")
    throw std::runtime_error("gungho_model port: orography option '" + s.orog_init_option + "' is not ported");
  log_event("Initialise surface altitude: Create surface altitude.");
  if (orography)
    log_event(s.orog_profile == "bell"     ? "set_orography_bell_spherical: Set analytic orography type to Spherical bell-shaped mountain."
              : s.orog_profile == "schar"  ? "set_orography_schar_cartesian: Set analytic orography type to Cartesian Schar mountain."
              : s.orog_profile == "agnesi" ? "set_orography_agnesi_cartesian: Set analytic orography type to Cartesian Agnesi mountain."
                                           : "set_orography_dcmip200_spherical: Set analytic orography type to spherical dcmip200 mountain.");
  else if (!ancil_orography)
    log_event("Initialise surface altitude: No initialisation option set for orography.");
  ancil::SurfaceAltitude surface_altitude;
  if (ancil_orography) {
    surface_altitude = ancil::read_surface_altitude(model);  // (and logs the two min/max lines)
    model.surface_altitude = std::make_shared<ancil::SurfaceAltitude>(surface_altitude);
  } else {
    log_event("Min/max srf_alt_w3 = " + fortran_e(0.0, 16, 8) + fortran_e(0.0, 16, 8));
    log_event("Min/max srf_alt_w0 = " + fortran_e(0.0, 16, 8) + fortran_e(0.0, 16, 8));
  }
  // Port of check_any_shifted: transport on the shifted mesh needs it built.
  {
    const NamelistTransport& t = s.transport;
    bool any_shifted = false;
    for (std::size_t i = 0; i < t.field_names.size(); ++i) {
      if ((t.equation_form[i] == 1 && t.field_names[i] != "density") || t.equation_form[i] == 3) any_shifted = true;
      if (t.scheme[i] == 2 && t.equation_form[i] == 2) any_shifted = true;
      if (t.scheme[i] == 3 && (t.vertical_method[i] == 2 || t.horizontal_method[i] == 2) && t.equation_form[i] == 2)
        any_shifted = true;
    }
    if (any_shifted) {
      model.shifted = std::make_unique<MeshLevel>();
      model.shifted->meshes.prime = make_shifted_mesh(model.config, *model.meshes.prime);
      model.shifted->meshes.twod = model.meshes.twod;
      model.shifted->coordinates = init_fem(model.config, model.shifted->meshes, model.spaces, false);
      if (model.aerosol_level) {  // (meshes_to_shift: the prime mesh and those of multires_coupling_mesh_tags)
        model.aerosol_shifted = std::make_unique<MeshLevel>();
        model.aerosol_shifted->meshes.prime = make_shifted_mesh(model.config, *model.aerosol_level->meshes.prime);
        model.aerosol_shifted->meshes.twod = model.aerosol_level->meshes.twod;
        model.aerosol_shifted->coordinates = init_fem(model.config, model.aerosol_shifted->meshes, model.spaces, false);
      }
    }
  }
  // Every mesh: prime, shifted, then the multigrid chain and the aerosol mesh. An ancillary surface altitude is mapped to the other meshes
  // (setup_orography_alg), which then have their own.
  std::vector<const Coordinates*> all_coordinates = {&model.coordinates};
  std::vector<const ancil::SurfaceAltitude*> altitude_of = {&surface_altitude};
  const auto add_mesh = [&](const Coordinates& c, const ancil::SurfaceAltitude& sa) {
    all_coordinates.push_back(&c);
    altitude_of.push_back(&sa);
  };
  std::vector<ancil::SurfaceAltitude> chain_altitude(model.coarse_levels.size());
  if (ancil_orography) chain_altitude = ancil::map_surface_altitude_to_chain(model, surface_altitude);
  ancil::SurfaceAltitude aerosol_altitude;
  if (ancil_orography && model.aerosol_level) aerosol_altitude = ancil::map_surface_altitude(model, surface_altitude, *model.aerosol_level);
  if (model.shifted) add_mesh(model.shifted->coordinates, surface_altitude);
  for (std::size_t i = 0; i < model.coarse_levels.size(); ++i) add_mesh(model.coarse_levels[i]->coordinates, chain_altitude[i]);
  if (model.aerosol_level) add_mesh(model.aerosol_level->coordinates, aerosol_altitude);
  if (model.aerosol_shifted) add_mesh(model.aerosol_shifted->coordinates, aerosol_altitude);
  if (ancil_orography || orography) {
    model.coordinates_before_orography = std::make_unique<Coordinates>(model.coordinates);
    Coordinates& flat = *model.coordinates_before_orography;
    for (int d = 0; d < 3; ++d) {
      flat.chi[d] = Field(model.coordinates.chi[d].fs_ptr(), "chi_before_orography");
      Kokkos::deep_copy(flat.chi[d].data(), model.coordinates.chi[d].data());
    }
  }
  for (std::size_t mesh_index = 0; mesh_index < all_coordinates.size(); ++mesh_index) {
    const Coordinates& c = *all_coordinates[mesh_index];
    if (ancil_orography) {
      log_event("assign_orography_field: Assigning orography from surface_altitude field.");
      ancil::assign_orography(s, model.config, c, *altitude_of[mesh_index]);
    } else if (orography) {
      log_event("assign_orography_field: Assigning analytic orography.");
      assign_analytic_orography(s, model.config, c);
    } else {
      log_event("assign_orography_field: Flat surface requested.");
    }
  }
  model.constants = std::make_unique<FemConstants>(model.meshes, model.coordinates, model.spaces, model.k_h, model.k_v);
  for (auto& level : model.coarse_levels)
    level->constants =
        std::make_unique<FemConstants>(level->meshes, level->coordinates, model.spaces, model.k_h, model.k_v);
  if (model.shifted)
    model.shifted->constants =
        std::make_unique<FemConstants>(model.shifted->meshes, model.shifted->coordinates, model.spaces);
  for (MeshLevel* level : {model.aerosol_level.get(), model.aerosol_shifted.get()})
    if (level) level->constants = std::make_unique<FemConstants>(level->meshes, level->coordinates, model.spaces);

  log_event("GungHo: Creating prognostics...");
  model.u = Field(model.fs(FsKind::W2), "u");
  model.rho = Field(model.fs(FsKind::W3), "rho");
  model.theta = Field(model.fs(FsKind::Wtheta), "theta");
  model.exner = Field(model.fs(FsKind::W3), "exner");
  for (Field& f : model.moist_dyn) f = Field(model.fs(FsKind::Wtheta), "moist_dyn");
  for (Field& f : model.mr) f = Field(model.fs(FsKind::Wtheta), "mr");
  model.height_w3 = compute_height(model, FsKind::W3);
  model.height_wth = compute_height(model, FsKind::Wtheta);

  log_event("Gungho: Initialising prognostic fields");
  const bool restart = starts_from_checkpoint(model);  // (a restart, or init_option 'checkpoint_dump')
  if (restart) {
    // gungho_init_fields' checkpoint branch (the physics fields follow with initialise_physics)
    read_checkpoint_prognostics(model);
  } else if (s.start_dump.on) {
    // init_fd_prognostics_dump, map_fd_to_prognostics: theta, rho, the mixing ratios and the wind from the dump,
    // then Exner pressure from hydrostatic balance (the wind and the physics fields follow below)
    start_dump_prognostics(model);
  } else if (s.gw.bryan_fritsch) {
    init_saturated_profile(model);
  } else if (s.test == "specified_profiles") {
    // init_gungho_prognostics: mixing ratios zero, theta and vapour from the
    // profiles, the moisture factors, then Exner and rho (no init_mr_fields).
    for (const Field& f : model.mr) builtins::setval_c(f, 0.0);
    init_theta_field(model);
    moist_dyn_factors(model);
    init_exner_field(model);
    init_rho_field(model);
  } else {
  init_theta_field(model);
  // The moisture factors start at one; init_mr_fields sets them.
  for (const Field& f : model.moist_dyn) builtins::setval_c(f, 1.0);
  init_exner_field(model);
  init_rho_field(model);
  if (s.gw.grabowski_clark)
    init_unsaturated_profile(model);
  else
    init_mr_fields(model);
  }
  if (s.perturb_init && !restart) {
    log_event("Gungho: Applying initial perturbation to theta");
    random_perturb_field(model.theta, s.perturb_magnitude, s.perturb_seed);
  }
  // The wind is the projection of an analytic profile; for 'none' that is the
  // solution of a mass-matrix system with a zero right-hand side.
  if (!s.start_dump.on && !restart) builtins::setval_c(model.u, 0.0);
  if (restart) {
    // (the wind came from the checkpoint)
  } else if (s.start_dump.on) {
    // (the wind came from the dump)
  } else if (s.smp_init_wind && s.wind_profile == "pw_linear") {
    sample_init_u(model);
  } else if (s.smp_init_wind) {
    // sample_initial_u_kernel: u0 dA on the x faces, -v0 dA on the y faces.
    const Field da = compute_da_at_w2(model);
    psy::invoke(init::sample_initial_u_kernel{}, model.u, da, s.wind_u, s.wind_v);
  } else {
  log_event("Initialise u with projection");
  if (s.wind_profile == "constant_uv" || s.wind_profile == "deep_baroclinic_steady" ||
      s.wind_profile == "deep_baroclinic_perturbed" || s.wind_profile == "solid_body_rotation_alt" ||
      s.wind_profile == "dcmip301")
    init_u_by_projection(model);
  }
  // The Fortran's init_lbcs_analytic_alg multiplies the wind by the LBC masks before the physics' first
  // map_physics_fields, whose split_wind exchanges u (overwriting the annexed dofs with the owners' values): the
  // analytic LBC fields keep the annexed dofs of this earlier u.
  Field u_for_lbc(model.fs(FsKind::W2), "u_for_lbc");
  Kokkos::deep_copy(u_for_lbc.data(), model.u.data());
  log_event("Gungho: Initialised prognostic fields");
  if (s.use_physics) initialise_physics(model);
  if (s.lam.on) {
    if (s.method != "semi_implicit" && s.method != "tr_bdf2")
      throw std::runtime_error("gungho_model port: limited-area models are ported for the semi-implicit and TR-BDF2 steppers only");
    lam_initialise(model, u_for_lbc);
  }

  // gungho_init_fields: the energy correction's starting energy and mass (after the ancillaries, with the derived fields set)
  if (s.use_physics && s.physics.encorr_usage != "none") {
    energy_correction_initialise(model);
    if (model.config.io.checkpoint_read) read_checkpoint_encorr(model);
  }

  if (s.method == "rk") model.timestep_method = std::make_unique<RkTimestep>(model);
  if (s.method == "semi_implicit") model.timestep_method = make_semi_implicit_timestep(model);
  if (s.method == "tr_bdf2") model.timestep_method = make_tr_bdf2_timestep(model);
  // gungho_init_fields reads the IAU increments; gungho_driver adds them to the initial state when they are instantaneous
  iau_initialise(model);
  iau_initial_update(model);
  nudging_initialise(model);
  initialise_output(model);
  if (s.use_physics && s.physics.write_conservation_diag) {
    conservation_algorithm(model);
    if (s.moisture_formulation != "dry") moisture_conservation(model, model.rho, model.mr, "Before timestep");
  }
}

void step(const std::string& /*program_name*/, Model& model, const int timestep) {
  advance_output(model, timestep);
  // gungho_driver's step: the LBCs read from a file are updated for the date the clock ticked to, before the step's start
  if (model.lam && model.lam->file) lbc_file_update(model, timestep);
  nudging_update(model, timestep);  // update_variable_fields of the nudging time axis
  iau_step(model, timestep);  // iau_main_alg
  log_event("Start of timestep " + std::to_string(timestep));
  model.timestep = timestep;
  // gungho_driver: the random-parameter scheme before the step
  if (model.atm) model.atm->random_parameters(timestep);
  // With no_timestepping the prognostic fields are not evolved.
  if (model.timestep_method) model.timestep_method->step(model);
  const Settings& s = model.settings;
  // gungho_step: the energy correction's fluxes, and its update every reset_hours hours
  if (s.use_physics && s.physics.encorr_usage != "none") energy_correction_step(model);
  if (s.use_physics && s.physics.write_conservation_diag) {
    // gungho_step: the budgets after the step, and the wind and theta ranges.
    conservation_algorithm(model);
    if (s.moisture_formulation != "dry") {
      moisture_conservation(model, model.rho, model.mr, "After timestep");
      if (model.atm && s.physics.cloud == "um") model.atm->moisture_fluxes();
    }
    log_field_minmax(LogLevel::Info, " u", model.u);
    log_field_minmax(LogLevel::Info, "theta", model.theta);
  }
  log_event("End of timestep " + std::to_string(timestep));
  write_diagnostics(model, timestep);
  // gungho_driver: the time-varying ancillaries are updated at the end of the step (ancil_option 'updating'), before output_model_data
  // writes the checkpoint (which so holds the updated fields)
  if (model.atm) model.atm->update_ancils(timestep);
  write_checkpoint(model, timestep);  // output_model_data
}

void finalise(const std::string& program_name, Model& model) {
  if (model.atm) {  // (LFRIC_RESIDENT=check)
    model.atm->store.check_residency();
    if (const CoarseAerosol* coarse = model.atm->coarse_aerosol()) coarse->store.check_residency();
  }
  std::vector<std::pair<Field, std::string>> fields = {{model.rho, "rho"}, {model.theta, "theta"}, {model.u, "u"}};
  if (model.settings.moisture_formulation != "dry")
    for (int i = 0; i < nummr; ++i) fields.push_back({model.mr[i], "mr" + std::to_string(i + 1)});
  checksum_alg(program_name, fields);
  model.timestep_method.reset();
  finalise_output(model);
}

}  // namespace gungho_model
