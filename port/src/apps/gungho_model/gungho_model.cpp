#include "apps/gungho_model/gungho_model.hpp"
#include "physics/kcap.hpp"
#include "apps/gungho_model/physics.hpp"
#include "apps/gungho_model/column_physics.hpp"
#include "apps/gungho_model/lam.hpp"

#include <cmath>
#include <limits>
#include <string>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <vector>

#include "infrastructure/fortran_format.hpp"
#include "infrastructure/log.hpp"
#include "infrastructure/namelist.hpp"
#include "infrastructure/parallel.hpp"
#include "science/algorithms.hpp"
#include "science/builtins.hpp"
#include "science/dynamics.hpp"
#include "science/operators.hpp"

namespace gungho_model {

using namespace lfric;

Settings Settings::from_file(const std::string& path) {
  const NamelistFile nml(path);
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
      for (const std::string& v : nml.get_string_list("timestepping", "inner_iterations_si"))
        s.inner_iterations_si.push_back(std::stoi(v));
    } else {
      for (const std::string& v : nml.get_string_list("timestepping", "inner_iterations_tr"))
        s.inner_iterations_tr.push_back(std::stoi(v));
      for (const std::string& v : nml.get_string_list("timestepping", "inner_iterations_bdf2"))
        s.inner_iterations_bdf2.push_back(std::stoi(v));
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
    si.split_w = nml.get_logical("mixed_solver", "split_w", true);
    si.monitor_convergence = nml.get_logical("mixed_solver", "monitor_convergence", true);
    si.fail_on_non_converged = nml.get_logical("mixed_solver", "fail_on_non_converged", true);
    si.guess_np1 = nml.get_logical("mixed_solver", "guess_np1", false);
    si.pressure_method = nml.get_string("helmholtz_solver", "method");
    si.pressure_preconditioner = nml.get_string("helmholtz_solver", "preconditioner");
    si.si_pressure_tolerance = nml.get_real("helmholtz_solver", "si_pressure_tolerance");
    si.si_pressure_a_tol = nml.get_real("helmholtz_solver", "si_pressure_a_tol");
    si.si_pressure_maximum_iterations = nml.get_int("helmholtz_solver", "si_pressure_maximum_iterations");
    si.pressure_monitor_convergence = nml.get_logical("helmholtz_solver", "monitor_convergence", true);
    si.pressure_fail_on_non_converged = nml.get_logical("helmholtz_solver", "fail_on_non_converged", true);
    si.normalise = nml.get_logical("helmholtz_solver", "normalise", false);
  }
  s.exner_from_eos = nml.get_logical("formulation", "exner_from_eos", false);
  s.p2theta_vert = nml.get_logical("formulation", "p2theta_vert", false);
  s.dry_static_adjust = nml.get_logical("formulation", "dry_static_adjust", false);
  s.lagged_orog = nml.get_logical("formulation", "lagged_orog", false);
  s.orog_init_option = nml.get_string("orography", "orog_init_option", "none");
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
  s.use_wavedynamics = nml.get_logical("formulation", "use_wavedynamics", true);
  if (s.use_physics) {
    Settings::Physics& ph = s.physics;
    ph.cloud = nml.get_string("section_choice", "cloud", "none");
    ph.evap_condense_placement = nml.get_string("physics", "evap_condense_placement", "fast");
    ph.sample_physics_scalars = nml.get_logical("physics", "sample_physics_scalars", true);
    ph.sample_physics_winds = nml.get_logical("physics", "sample_physics_winds", true);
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
      } else if (k == "spectral_gwd" && v == "um") {
        ph.um_physics = true;
      } else if (v != "none" && ph.unported.empty()) {
        ph.unported = std::string(key) + "='" + v + "'";
      }
    }
    for (const auto& [group, key] : std::vector<std::pair<std::string, std::string>>{
             {"section_choice", "iau"}, {"section_choice", "iau_sst"},
             {"section_choice", "iau_surf"}})
      if (nml.get_logical(group, key, false) && ph.unported.empty()) ph.unported = key + "=.true.";
    ph.write_conservation_diag = nml.get_logical("io", "write_conservation_diag", false);
    // conservation.cpp and moisture_conservation: dry runs only.
    ph.external_forcing = nml.get_logical("section_choice", "external_forcing", false);
    if (ph.external_forcing) {
      ph.theta_forcing = nml.get_string("external_forcing", "theta_forcing", "none");
      ph.wind_forcing = nml.get_string("external_forcing", "wind_forcing", "none");
      if (ph.theta_forcing != "none" && ph.theta_forcing != "held_suarez" && ph.theta_forcing != "earth_like" &&
          ph.theta_forcing != "tidally_locked_earth" && ph.theta_forcing != "shallow_hot_jupiter" &&
          ph.theta_forcing != "deep_hot_jupiter" && ph.theta_forcing != "temp_tend" &&
          ph.unported.empty())
        ph.unported = "theta_forcing='" + ph.theta_forcing + "'";
      if (ph.wind_forcing != "none" && ph.wind_forcing != "held_suarez" && ph.wind_forcing != "profile" &&
          ph.unported.empty())
        ph.unported = "wind_forcing='" + ph.wind_forcing + "'";
      ph.vapour_forcing_kind = nml.get_string("external_forcing", "vapour_forcing", "none");
      if (ph.vapour_forcing_kind != "none" && ph.vapour_forcing_kind != "profile" && ph.unported.empty())
        ph.unported = "vapour_forcing='" + ph.vapour_forcing_kind + "'";
      // The profile namelists: number_heights values at each of number_times
      // times (u and v for a wind).
      const auto read_forcing = [&](const std::string& group, const char* data_key, const char* data_v_key,
                                    ProfileForcing& f) {
        f.coordinate = nml.get_string(group, "coordinate", "height");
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
        ph.vapour_relax.variable = nml.get_string("vapour_relax", "variable", "mr");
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
    if (nml.get_string("energy_correction", "encorr_usage", "none") != "none" && ph.unported.empty())
      ph.unported = "encorr_usage";
  }
  s.lam.on = nml.get_logical("boundaries", "limited_area", false);
  if (s.lam.on) {
    Settings::Lam& l = s.lam;
    if (nml.get_string("boundaries", "lbc_method") != "coordinate_based")
      throw std::runtime_error("gungho_model port: only coordinate-based limited-area boundaries are ported");
    if (nml.get_string("base_mesh", "topology", "fully_periodic") != "fully_periodic")
      throw std::runtime_error("gungho_model port: limited-area models are ported on periodic meshes only");
    l.boundary_s = nml.get_int("boundaries", "boundary_s");
    l.boundary_n = nml.get_int("boundaries", "boundary_n");
    l.boundary_e = nml.get_int("boundaries", "boundary_e");
    l.boundary_w = nml.get_int("boundaries", "boundary_w");
    l.rim_width_ns = nml.get_int("boundaries", "rim_width_ns");
    l.rim_width_ew = nml.get_int("boundaries", "rim_width_ew");
    l.outer_width_ew = nml.get_int("boundaries", "outer_width_ew");
    l.inner_width_ew = nml.get_int("boundaries", "inner_width_ew");
    if (nml.raw("boundaries", "outer_width_ns")) l.outer_width_ns = nml.get_int("boundaries", "outer_width_ns");
    if (nml.raw("boundaries", "inner_width_ns")) l.inner_width_ns = nml.get_int("boundaries", "inner_width_ns");
    l.edge_cells_ns = nml.get_int("boundaries", "edge_cells_ns");
    l.edge_cells_ew = nml.get_int("boundaries", "edge_cells_ew");
    l.normal_only = nml.get_logical("boundaries", "normal_only", true);
    if (!l.normal_only) throw std::runtime_error("gungho_model port: normal_only = .false. is not ported");
    l.blend_frequency = nml.get_string("boundaries", "blend_frequency", "inner");
    l.lbc_option = nml.get_string("initialization", "lbc_option", "none");
    if (l.lbc_option != "analytic")
      throw std::runtime_error("gungho_model port: only analytic lateral boundary conditions are ported");
    l.tau_r = nml.get_real("timestepping", "tau_r");
  }
  s.horizontal_transport_predictor = nml.get_logical("formulation", "horizontal_transport_predictor", false);
  s.horizontal_physics_predictor = nml.get_logical("formulation", "horizontal_physics_predictor", false);
  s.limit_cfl = nml.get_logical("checks", "limit_cfl", false);
  s.solver.method = nml.get_string("solver", "method");
  s.solver.preconditioner = nml.get_string("solver", "preconditioner");
  s.solver.maximum_iterations = nml.get_int("solver", "maximum_iterations");
  s.solver.tolerance = nml.get_real("solver", "tolerance");
  s.solver.monitor_convergence = nml.get_logical("solver", "monitor_convergence", true);
  s.solver.fail_on_non_converged = nml.get_logical("solver", "fail_on_non_converged", true);

  s.transport.max_vert_cfl_calc = nml.get_string("transport", "max_vert_cfl_calc", "uniform");
  s.transport.cfl_mol_3d_stab = nml.get_real("transport", "cfl_mol_3d_stab");
  if (nml.raw("transport", "cfl_mol_2d_stab")) s.transport.cfl_mol_2d_stab = nml.get_real("transport", "cfl_mol_2d_stab");
  if (nml.raw("transport", "cfl_mol_1d_stab")) s.transport.cfl_mol_1d_stab = nml.get_real("transport", "cfl_mol_1d_stab");
  s.transport.dry_field_name = nml.get_string("transport", "dry_field_name", "density");
  s.transport.si_outer_transport = nml.get_string("transport", "si_outer_transport", "none");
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
    for (const std::string& v : nml.get_string_list("transport", "min_value")) t.min_value.push_back(std::stod(v));
    t.ffsl_inner_order = nml.get_int("transport", "ffsl_inner_order");
    t.ffsl_outer_order = nml.get_int("transport", "ffsl_outer_order");
    t.dep_pt_stencil_extent = nml.get_int("transport", "dep_pt_stencil_extent");
    t.ffsl_unity_3d = nml.get_logical("transport", "ffsl_unity_3d", false);
    t.panel_edge_high_order = nml.get_logical("transport", "panel_edge_high_order", true);
    t.adjust_vhv_wind = nml.get_logical("transport", "adjust_vhv_wind", false);
    t.wind_mono_top = nml.get_logical("transport", "wind_mono_top", false);
    t.theta_dispersion_correction = nml.get_logical("transport", "theta_dispersion_correction", false);
    // Transport only runs with wave dynamics (lfric_atm's single-column
    // configurations set theta_variable = 'moist' with use_wavedynamics off).
    t.theta_variable = nml.get_string("transport", "theta_variable", "dry");
    if (s.use_wavedynamics && t.theta_variable != "dry" && t.theta_variable != "virtual_dry")
      throw std::runtime_error("gungho_model port: only theta_variable = 'dry' and 'virtual_dry' are ported");
    t.adjust_theta = nml.get_logical("transport", "adjust_theta", false);
    if (t.adjust_theta) t.adjust_theta_above = nml.get_real("transport", "adjust_theta_above");
    t.share_stencil_extent = nml.get_logical("departure_points", "share_stencil_extent", true);
    t.departure_horizontal_limit = nml.get_string("departure_points", "horizontal_limit", "cap");
  }

  s.rotating = nml.get_logical("formulation", "rotating", false);
  s.viscosity = nml.get_logical("mixing", "viscosity", false);
  if (s.viscosity) s.viscosity_mu = nml.get_real("mixing", "viscosity_mu");
  if (nml.get_logical("mixing", "leonard_term", false))
    throw std::runtime_error("gungho_model port: the Leonard term is not ported");
  s.smagorinsky.on = nml.get_logical("mixing", "smagorinsky", false);
  if (s.smagorinsky.on && nml.get_logical("formulation", "use_physics", false) && nml.get_string("physics", "smagorinsky_placement") == "fast" &&
      nml.get_string("section_choice", "boundary_layer", "none") == "um") {
    // smagorinsky_alg at the end of fast_physics_alg, with the UM boundary layer's diffusion coefficients
    s.smagorinsky.fast_um = true;
    s.smagorinsky.on = false;
    Settings::Smagorinsky& sm = s.smagorinsky;
    sm.mix_factor = nml.get_real("mixing", "mix_factor");
    sm.max_diff_factor = nml.get_real("mixing", "max_diff_factor");
    sm.conservative_diffusion = nml.get_logical("mixing", "conservative_diffusion");
    sm.density_weighted = nml.get_logical("mixing", "density_weighted");
    sm.fullstress = nml.get_logical("mixing", "fullstress", false);
    sm.use_geo = nml.get_string("mixing", "smag_l_calc") == "UseGeo";
  }
  if (s.smagorinsky.on) {
    Settings::Smagorinsky& sm = s.smagorinsky;
    sm.mix_factor = nml.get_real("mixing", "mix_factor");
    sm.max_diff_factor = nml.get_real("mixing", "max_diff_factor");
    sm.conservative_diffusion = nml.get_logical("mixing", "conservative_diffusion");
    sm.density_weighted = nml.get_logical("mixing", "density_weighted");
    sm.fullstress = nml.get_logical("mixing", "fullstress", false);
    sm.use_geo = nml.get_string("mixing", "smag_l_calc") == "UseGeo";
    if (!nml.get_logical("formulation", "use_physics", false))
      throw std::runtime_error("gungho_model port: Smagorinsky mixing needs use_physics (its shear is a derived field)");
    if (nml.get_string("physics", "smagorinsky_placement") != "end")
      throw std::runtime_error("gungho_model port: only smagorinsky_placement = 'end' is ported");
    if (nml.get_string("section_choice", "boundary_layer", "none") != "none")
      throw std::runtime_error("gungho_model port: Smagorinsky mixing with a boundary-layer scheme is not ported");
    if (!sm.conservative_diffusion)
      throw std::runtime_error("gungho_model port: only conservative_diffusion Smagorinsky mixing is ported");
  }
  s.shallow = nml.get_logical("formulation", "shallow", true);
  s.init_exner_bt = nml.get_logical("formulation", "init_exner_bt", true);
  s.eos_method = nml.get_string("formulation", "eos_method");
  s.moisture_formulation = nml.get_string("formulation", "moisture_formulation");
  s.moisture_in_solver = nml.get_logical("formulation", "moisture_in_solver", false);
  s.theta_moist_source = nml.get_logical("formulation", "theta_moist_source", false);
  s.solver_moisture_conservation = nml.get_logical("formulation", "solver_moisture_conservation", false);

  s.test = nml.get_string("idealised", "test");
  s.pressure_method = nml.get_string("initial_pressure", "method");
  s.wind_profile = nml.get_string("initial_wind", "profile");
  s.smp_init_wind = nml.get_logical("initial_wind", "smp_init_wind", false);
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
  s.gw.isothermal = s.test == "isot_atm";
  s.gw.planar = nml.get_string("base_mesh", "geometry", "spherical") == "planar";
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

// The mesh coordinates evaluated at the nodal points of a function space:
// what LFRic kernels do with "chi_basis" evaluated on another space.
class NodalCoordinates {
 public:
  NodalCoordinates(const Coordinates& c, const FunctionSpace& target)
      : c_(c),
        wx_(c.chi[0].fs()),
        chi1_(Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), c.chi[0].data())),
        chi2_(Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), c.chi[1].data())),
        chi3_(Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), c.chi[2].data())),
        panel_(Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), c.panel_id.data())) {
    if (!c.transform.xyz && c.transform.to_stretch)
      throw std::runtime_error("gungho_model port: stretched meshes are not ported");
    std::vector<std::array<r_def, 3>> nodes;
    for (int df = 0; df < target.ndf(); ++df) nodes.push_back(target.nodal_coords(df));
    basis_ = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), wx_.basis_at(nodes, false));
  }

  // The coordinates (chi_1, chi_2, chi_3) at node df of the target space, in
  // layer k of a cell.
  void chi(const int cell, const int k, const int df, r_def out[3]) const {
    out[0] = out[1] = out[2] = 0.0;
    for (int dfc = 0; dfc < wx_.ndf(); ++dfc) {
      const int i = wx_.dofmap_host(cell, dfc) + k;
      out[0] = out[0] + chi1_(i) * basis_(0, dfc, df);
      out[1] = out[1] + chi2_(i) * basis_(0, dfc, df);
      out[2] = out[2] + chi3_(i) * basis_(0, dfc, df);
    }
  }

  r_def basis(const int dfc, const int df) const { return basis_(0, dfc, df); }

  // The same point in Cartesian coordinates (port of chi2xyz).
  void xyz(const int cell, const int k, const int df, r_def out[3]) const {
    r_def coords[3];
    chi(cell, k, df, coords);
    if (c_.transform.xyz) {
      out[0] = coords[0];
      out[1] = coords[1];
      out[2] = coords[2];
    } else {
      const int ipanel = static_cast<int>(panel_(c_.panel_id.fs().dofmap_host(cell, 0)));
      coords::alphabetar2xyz(coords[0], coords[1], coords[2] + c_.transform.scaled_radius, ipanel, out[0], out[1],
                             out[2]);
    }
  }

 private:
  const Coordinates& c_;
  const FunctionSpace& wx_;
  Kokkos::View<r_def*, Kokkos::HostSpace> chi1_, chi2_, chi3_, panel_;
  Kokkos::View<r_def***, Kokkos::HostSpace> basis_;
};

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
  bring_coordinates_up_to_date(c);
  const Field height(fs, "height");
  const NodalCoordinates nodes(c, *fs);
  const HostData h = host_copy(height);
  const int nlayers = fs->nlayers();
  for (int cell = 0; cell < fs->mesh().last_halo_cell(1); ++cell)
    for (int df = 0; df < fs->ndf(); ++df)
      for (int k = 0; k < nlayers; ++k) {
        r_def coords[3];
        nodes.chi(cell, k, df, coords);
        if (c.transform.xyz && fs->mesh().is_spherical()) {  // (on a plane the height is chi_3)
          h(fs->dofmap_host(cell, df) + k) =
              std::sqrt(coords[0] * coords[0] + coords[1] * coords[1] + coords[2] * coords[2]) -
              c.transform.scaled_radius;
        } else {
          h(fs->dofmap_host(cell, df) + k) = coords[2];
        }
      }
  store(height, h);
  return height;
}

// Port of get_height_fv for the continuous spaces W1 and W2 (height_continuous_kernel): each cell adds, dof by dof of
// the chi space, rmultiplicity * chi_3 * basis; planar (the height is chi_3).
Field compute_height_continuous(Model& model, const FsKind kind) {
  const Coordinates& c = model.coordinates;
  const auto fs = model.fs(kind);
  bring_coordinates_up_to_date(c);
  const Field height(fs, "height");
  const NodalCoordinates nodes(c, *fs);
  if (c.transform.xyz && fs->mesh().is_spherical()) throw std::runtime_error("gungho_model port: spherical continuous heights are not ported");
  const FunctionSpace& wx = c.chi[0].fs();
  const HostData chi3 = host_copy(c.chi[2]);
  const int nlayers = fs->nlayers(), ncells = fs->ncell();
  HostData h = host_copy(height);
  std::vector<r_def> mult(h.extent(0), 0.0), rm(h.extent(0));
  for (int cell = 0; cell < ncells; ++cell)
    for (int df = 0; df < fs->ndf(); ++df)
      for (int k = 0; k < nlayers; ++k) mult[fs->dofmap_host(cell, df) + k] += 1.0;
  for (std::size_t i = 0; i < mult.size(); ++i) rm[i] = 1.0 / mult[i];
  for (std::size_t i = 0; i < h.extent(0); ++i) h(i) = 0.0;
  for (int cell = 0; cell < ncells; ++cell)
    for (int df = 0; df < fs->ndf(); ++df)
      for (int dfc = 0; dfc < wx.ndf(); ++dfc) {
        const r_def b = nodes.basis(dfc, df);
        for (int k = 0; k < nlayers; ++k) {
          const int hi = fs->dofmap_host(cell, df) + k;
          h(hi) = h(hi) + rm[hi] * chi3(wx.dofmap_host(cell, dfc) + k) * b;
        }
      }
  store(height, h);
  return height;
}

namespace {

void require_gravity_wave_test(const Settings& s) {
  if (s.test != "gravity_wave" && s.test != "const_lapse_rate" && s.test != "deep_baroclinic_wave" &&
      s.test != "solid_body_rotation_alt" && s.test != "isot_atm" && s.test != "specified_profiles" &&
      s.test != "isot_cold_atm" && s.test != "cold_bubble_x" && s.test != "bryan_fritsch" &&
      s.test != "grabowski_clark" && s.test != "warm_bubble" && s.test != "warm_bubble_3d")
    throw std::runtime_error("gungho_model port: only the 'gravity_wave', 'const_lapse_rate' and 'deep_baroclinic_wave' idealised tests are ported, not '" +
                             s.test + "'");
}

// Port of vert_balance_code (one column per cell): Newton iterations for the
// Exner pressure at each W3 level so the column is hydrostatic with the
// specified absolute temperature and/or relative humidity; theta and the
// vapour are set from the balanced Exner pressure.
void vert_balance(Model& model, const NodalCoordinates& nodes, const HostData theta, const HostData mr_v,
                  const HostData& temp_specified, const HostData& vapour_specified, const HostData& height_wt,
                  const int ncells) {
  const Settings& s = model.settings;
  const FunctionSpace& wt = model.theta.fs();
  const FunctionSpace& w3 = model.exner.fs();
  const HostData height_w3 = host_copy(model.height_w3);
  const int nlayers = wt.nlayers();
  const bool absolute = s.temp_profile_variable == "absolute";
  const bool rh = s.vapour_profile_variable == "rh";
  const r_def recip_epsilon = gas_constant_h2o / s.rd;
  const r_def eps = 1.0e-5;
  const int nitns = 100;
  const r_def tol = 8.0 * std::numeric_limits<r_def>::epsilon();  // 8 * spacing(1.0)
  std::vector<r_def> dz(nlayers + 1), g_local(nlayers), wgt(nlayers + 1), exner_itn(nlayers + 1);

  // calc_balance: theta and mr_v (written back) from the specified values at
  // the interpolated Exner pressure, and the hydrostatic residual.
  const auto calc_balance = [&](const r_def exner_above, const r_def exner_below, r_def& th, r_def& mv,
                                const r_def ts, const r_def vs, const r_def dzk, const r_def w, const r_def g) {
    const r_def exner_theta = (1.0 - w) * exner_below + w * exner_above;
    r_def temp;
    if (!absolute) {
      th = ts;
      temp = th * exner_theta;
    } else {
      temp = ts;
      th = temp / exner_theta;
    }
    if (!rh) {
      mv = vs;
    } else {
      const r_def p = s.p_zero * std::pow(exner_theta, 1.0 / s.kappa);
      mv = vs * qsaturation(temp, 0.01 * p);
    }
    const r_def theta_virtual = (1.0 + recip_epsilon * mv) * th / (1.0 + mv);
    return g + s.cp * theta_virtual * (exner_above - exner_below) / dzk;
  };

  for (int cell = 0; cell < ncells; ++cell) {
    const int mt = wt.dofmap_host(cell, 0), mt2 = wt.dofmap_host(cell, 1), m3 = w3.dofmap_host(cell, 0);
    r_def xyz[3];
    nodes.xyz(cell, 0, 0, xyz);
    exner_itn[0] = idealised::analytic_pressure(s.gw, xyz);
    for (int k = 0; k < nlayers; ++k) {
      if (s.shallow) {
        g_local[k] = s.gravity;
      } else {
        const r_def ratio = s.planet_radius / (s.planet_radius + height_wt(mt + k));
        g_local[k] = s.gravity * (ratio * ratio);
      }
    }
    wgt[0] = 0.0;
    dz[0] = height_w3(m3) - height_wt(mt);
    for (int k = 1; k < nlayers; ++k) {
      dz[k] = height_w3(m3 + k) - height_w3(m3 + k - 1);
      wgt[k] = (height_wt(mt + k) - height_w3(m3 + k - 1)) / dz[k];
    }
    {
      const int k = nlayers - 1;
      dz[k + 1] = height_wt(mt2 + k) - height_w3(m3 + k);
      wgt[k + 1] = (height_wt(mt2 + k) - height_w3(m3 + k - 1)) / dz[k];
    }
    if (!absolute) {
      for (int k = 0; k < nlayers; ++k)
        exner_itn[k + 1] = exner_itn[k] - g_local[k] * dz[k] / (s.cp * theta(mt + k));
    } else {
      exner_itn[0] = std::log(exner_itn[0]);
      for (int k = 0; k < nlayers; ++k)
        exner_itn[k + 1] = exner_itn[k] - g_local[k] * dz[k] / (s.cp * temp_specified(mt + k));
      for (r_def& e : exner_itn) e = std::exp(e);
    }
    for (int k = 0; k < nlayers; ++k) {
      r_def delta_exner = 0.0;
      for (int itn = 0; itn < nitns; ++itn) {
        const auto bal = [&](const r_def above) {
          return calc_balance(above, exner_itn[k], theta(mt + k), mr_v(mt + k), temp_specified(mt + k),
                              vapour_specified(mt + k), dz[k], wgt[k], g_local[k]);
        };
        const r_def balance_zero = bal(exner_itn[k + 1]);
        const r_def balance_minus = bal((1.0 - eps) * exner_itn[k + 1]);
        const r_def balance_plus = bal((1.0 + eps) * exner_itn[k + 1]);
        const r_def dbalance_dexner = (balance_plus - balance_minus) / (2.0 * exner_itn[k + 1] * eps);
        delta_exner = -balance_zero / dbalance_dexner;
        exner_itn[k + 1] = exner_itn[k + 1] + delta_exner;
        if (std::abs(delta_exner) <= tol) break;
      }
      if (std::abs(delta_exner) > tol)
        throw std::runtime_error("vert_balance: iteration failed at k = " + std::to_string(k));
    }
    const r_def exner_top = std::exp((1.0 - wgt[nlayers]) * std::log(exner_itn[nlayers - 1]) +
                                     wgt[nlayers] * std::log(exner_itn[nlayers]));
    const int top = mt2 + nlayers - 1;
    r_def t_abs_top;
    if (absolute) {
      t_abs_top = temp_specified(top);
      theta(top) = t_abs_top / exner_top;
    } else {
      t_abs_top = exner_top * theta(top);
    }
    if (rh) {
      const r_def p_top = s.p_zero * std::pow(exner_top, 1.0 / s.kappa);
      mr_v(top) = vapour_specified(top) * qsaturation(t_abs_top, 0.01 * p_top);
    }
    for (int k = 0; k < nlayers; ++k)
      calc_balance(exner_itn[k + 1], exner_itn[k], theta(mt + k), mr_v(mt + k), temp_specified(mt + k),
                   vapour_specified(mt + k), dz[k], wgt[k], g_local[k]);
  }
}

// Port of initial_theta_code: sample the analytic potential temperature at
// the Wtheta nodes.
void init_theta_field(Model& model) {
  const Settings& s = model.settings;
  require_gravity_wave_test(s);
  bring_coordinates_up_to_date(model.coordinates);
  const FunctionSpace& wt = model.theta.fs();
  const NodalCoordinates nodes(model.coordinates, wt);
  const HostData theta = host_copy(model.theta);
  if (s.test == "specified_profiles") {
    // init_thermo_profile_alg: theta (and, moist, the vapour) interpolated
    // from the namelist profiles in height (profile_interp_code, extrapolating
    // with the end values); then, for an absolute-temperature or a relative-
    // humidity profile, vert_balance_code. Its Exner pressure is discarded
    // (init_exner_field follows), so only theta and the vapour are kept.
    const HostData height = host_copy(model.height_wth);
    const int top_df = wt.nlayers() + wt.ndf() - 2;
    const int ncells = wt.mesh().last_halo_cell(1);
    const auto interpolate = [&](const std::vector<r_def>& pd, const std::vector<r_def>& ph, HostData& out) {
      const int n = static_cast<int>(pd.size());
      const bool reversed = ph[n - 1] < ph[0];
      const r_def coord_lowest = reversed ? ph[n - 1] : ph[0], data_at_lowest = reversed ? pd[n - 1] : pd[0];
      const r_def coord_highest = reversed ? ph[0] : ph[n - 1], data_at_highest = reversed ? pd[0] : pd[n - 1];
      for (int cell = 0; cell < ncells; ++cell)
        for (int k = 0; k <= top_df; ++k) {
          const int kp = wt.dofmap_host(cell, 0) + k;
          if (n == 1) {
            out(kp) = pd[0];
          } else if (top_df + 1 == n) {
            out(kp) = pd[k];
          } else if (height(kp) <= coord_lowest) {
            out(kp) = data_at_lowest;
          } else if (height(kp) >= coord_highest) {
            out(kp) = data_at_highest;
          } else {
            int i = 0;
            for (; i < n - 1; ++i)
              if ((ph[i + 1] - height(kp)) * (height(kp) - ph[i]) >= 0.0) break;
            const r_def w = (height(kp) - ph[i]) / (ph[i + 1] - ph[i]);
            out(kp) = (1.0 - w) * pd[i] + w * pd[i + 1];
          }
        }
    };
    const bool moist = s.moisture_formulation != "dry";
    HostData temp_specified("temp_specified", theta.extent(0));
    HostData vapour_specified("vapour_specified", theta.extent(0));
    interpolate(s.profile_data, s.profile_heights, temp_specified);
    if (moist) interpolate(s.vapour_profile_data, s.vapour_profile_heights, vapour_specified);
    HostData mr_v = host_copy(model.mr[imr_v]);
    for (int cell = 0; cell < ncells; ++cell)
      for (int k = 0; k <= top_df; ++k) {
        const int kp = wt.dofmap_host(cell, 0) + k;
        theta(kp) = temp_specified(kp);
        mr_v(kp) = moist ? vapour_specified(kp) : 0.0;
      }
    if (s.temp_profile_variable != "potential" || (moist && s.vapour_profile_variable != "mr"))
      vert_balance(model, nodes, theta, mr_v, temp_specified, vapour_specified, height, ncells);
    if (s.theta_perturb_random) {
      // random_perturb_kernel: pert(0:nlayers-1) from RANDOM_NUMBER, scaled to +-theta_pert_size, added where the
      // height lies in [start, end]. gungho_model_mod seeds RANDOM_NUMBER with perturb_seed_in + rank * 1234567,
      // where perturb_seed_in is perturb_seed with perturb_init on and 0 otherwise.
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
    store(model.mr[imr_v], mr_v);
    return;
  }
  for (int cell = 0; cell < wt.mesh().last_halo_cell(1); ++cell)
    for (int k = 0; k < wt.nlayers(); ++k)
      for (int df = 0; df < wt.ndf(); ++df) {
        r_def xyz[3];
        nodes.xyz(cell, k, df, xyz);
        theta(wt.dofmap_host(cell, df) + k) = idealised::analytic_temperature(s.gw, xyz);
      }
  store(model.theta, theta);
}

// Port of hydrostatic_exner_code: integrate hydrostatic balance up (or down)
// each column from the analytic pressure at its bottom (or top).
void init_exner_field(Model& model, const Field& exner_out);
void init_exner_field(Model& model) { init_exner_field(model, model.exner); }
void init_exner_field(Model& model, const Field& exner_out) {
  const Settings& s = model.settings;
  require_gravity_wave_test(s);
  if (s.pressure_method == "sampled") {
    // initial_exner_sample_code: the analytic Exner pressure at each W3 node.
    bring_coordinates_up_to_date(model.coordinates);
    const FunctionSpace& w3 = model.exner.fs();
    const NodalCoordinates nodes(model.coordinates, w3);
    HostData exner = host_copy(exner_out);
    for (int cell = 0; cell < w3.mesh().last_edge_cell(); ++cell)
      for (int k = 0; k < w3.nlayers(); ++k)
        for (int df = 0; df < w3.ndf(); ++df) {
          r_def xyz[3];
          nodes.xyz(cell, k, df, xyz);
          exner(w3.dofmap_host(cell, df) + k) = idealised::analytic_pressure(s.gw, xyz);
        }
    store(exner_out, exner);
    return;
  }
  if (s.pressure_method != "balanced")
    throw std::runtime_error("gungho_model port: only the 'balanced' and 'sampled' initial pressures are ported");
  bring_coordinates_up_to_date(model.coordinates);
  const FunctionSpace& w3 = model.exner.fs();
  const FunctionSpace& wt = model.theta.fs();
  const NodalCoordinates nodes(model.coordinates, wt);
  const HostData exner = host_copy(exner_out), theta = host_copy(model.theta);
  const HostData gas = host_copy(model.moist_dyn[gas_law]), tot = host_copy(model.moist_dyn[total_mass]);
  const HostData height_wt = host_copy(model.height_wth), height_w3 = host_copy(model.height_w3);
  const int nlayers = w3.nlayers();
  std::vector<r_def> g_local(nlayers);

  for (int cell = 0; cell < w3.mesh().last_edge_cell(); ++cell) {
    const int m3 = w3.dofmap_host(cell, 0), mt = wt.dofmap_host(cell, 0);
    const int layers_offset = s.init_exner_bt ? 0 : nlayers - 1;
    const int wt_dof = s.init_exner_bt ? 0 : 1;
    r_def xyz[3];
    nodes.xyz(cell, layers_offset, wt_dof, xyz);
    const r_def exner_start = idealised::analytic_pressure(s.gw, xyz);

    for (int k = 0; k < nlayers; ++k) {
      if (s.shallow) {
        g_local[k] = s.gravity;
      } else {
        const r_def ratio = s.planet_radius / (s.planet_radius + height_wt(mt + k));
        g_local[k] = s.gravity * (ratio * ratio);
      }
    }
    const auto theta_moist = [&](const int k) { return gas(mt + k) * theta(mt + k) / tot(mt + k); };
    if (s.init_exner_bt) {
      r_def dz = height_w3(m3) - height_wt(mt);
      exner(m3) = exner_start - g_local[0] * dz / (s.cp * theta_moist(0));
      for (int k = 1; k < nlayers; ++k) {
        dz = height_w3(m3 + k) - height_w3(m3 + k - 1);
        exner(m3 + k) = exner(m3 + k - 1) - g_local[k] * dz / (s.cp * theta_moist(k));
      }
    } else {
      r_def dz = height_wt(mt + nlayers) - height_w3(m3 + nlayers - 1);
      exner(m3 + nlayers - 1) = exner_start + g_local[nlayers - 1] * dz / (s.cp * theta_moist(nlayers));
      for (int k = nlayers - 1; k >= 1; --k) {
        dz = height_w3(m3 + k) - height_w3(m3 + k - 1);
        exner(m3 + k - 1) = exner(m3 + k) + g_local[k - 1] * dz / (s.cp * theta_moist(k));
      }
    }
  }
  store(exner_out, exner);
}

// Port of sample_eos_rho_code: density from the equation of state, with
// Exner pressure and potential temperature sampled at the W3 nodes.
// Port of project_eos_rho_code followed by the inverse W3 mass matrix:
// density from the equation of state projected onto W3 with quadrature.
void init_rho_projected(Model& model) {
  const Settings& s = model.settings;
  for (const Field* f : {&model.exner, &model.theta, &model.moist_dyn[gas_law]}) ops::exchange_if_dirty(*f);
  const Coordinates& c = model.coordinates;
  const auto g = ops::make_geometry(c);
  const kernels::QuadratureViews& q = model.constants->quadrature();
  const FunctionSpace &w3 = model.rho.fs(), &wt = model.theta.fs();
  const kernels::Basis basis_w3 = w3.basis_at(q.points, false), basis_wt = wt.basis_at(q.points, false);
  const kernels::Basis basis_chi = c.chi[0].fs().basis_at(q.points, false);
  const kernels::Basis diff_basis_chi = c.chi[0].fs().basis_at(q.points, true);
  const Field r_rho(model.rho.fs_ptr(), "r_rho");
  builtins::setval_c(r_rho, 0.0);
  const auto rhs = r_rho.data();
  const kernels::ConstData ex = model.exner.data(), th = model.theta.data(), gas = model.moist_dyn[gas_law].data();
  const kernels::Dofmap map_w3 = w3.dofmap(), map_wt = wt.dofmap();
  const int nlayers = w3.nlayers(), ndf_w3 = w3.ndf(), ndf_wt = wt.ndf(), nqp_h = q.nqp_h, nqp_v = q.nqp_v;
  const auto wh = q.wqp_h, wv = q.wqp_v;
  const r_def kappa = s.kappa, rd = s.rd, p_zero = s.p_zero;
  if (ndf_w3 > kernels::max_ndf_local || ndf_wt > kernels::max_ndf_local)
    throw std::runtime_error("gungho_model port: project_eos_rho: space too large");
  psy::for_each_cell(
      "project_eos_rho", w3.mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        const int ipanel = static_cast<int>(g.panel_id(g.map_pid(cell, 0)));
        r_def chi1_e[kernels::max_ndf_chi], chi2_e[kernels::max_ndf_chi], chi3_e[kernels::max_ndf_chi];
        for (int k = 0; k < nlayers; ++k) {
          kernels::gather_chi(g, cell, k, chi1_e, chi2_e, chi3_e);
          r_def exner_e[kernels::max_ndf_local], theta_vd_e[kernels::max_ndf_local];
          for (int df3 = 0; df3 < ndf_w3; ++df3) exner_e[df3] = ex(map_w3(cell, df3) + k);
          for (int dft = 0; dft < ndf_wt; ++dft)
            theta_vd_e[dft] = th(map_wt(cell, dft) + k) * gas(map_wt(cell, dft) + k);
          for (int df = 0; df < ndf_w3; ++df) {
            r_def rhs_e = 0.0;
            for (int qp2 = 0; qp2 < nqp_v; ++qp2)
              for (int qp1 = 0; qp1 < nqp_h; ++qp1) {
                const int p = qp1 + qp2 * nqp_h;
                r_def jac[3][3], dj;
                coords::quadrature_coordinate_jacobian(g.transform, g.ndf_chi, chi1_e, chi2_e, chi3_e, ipanel,
                                                      basis_chi, diff_basis_chi, p, jac, dj);
                r_def exner_at_quad = 0.0;
                for (int df3 = 0; df3 < ndf_w3; ++df3) exner_at_quad = exner_at_quad + exner_e[df3] * basis_w3(0, df3, p);
                r_def theta_vd_at_quad = 0.0;
                for (int dft = 0; dft < ndf_wt; ++dft)
                  theta_vd_at_quad = theta_vd_at_quad + theta_vd_e[dft] * basis_wt(0, dft, p);
                const r_def integrand = basis_w3(0, df, p) * (p_zero * Kokkos::pow(exner_at_quad, (1.0 - kappa) / kappa)) /
                                        (rd * theta_vd_at_quad) * dj;
                rhs_e = rhs_e + wh(qp1) * wv(qp2) * integrand;
              }
            rhs(map_w3(cell, df) + k) = rhs_e;
          }
        }
      });
  r_rho.set_dirty();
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
  ops::exchange_if_dirty(model.theta);
  const FunctionSpace& w3 = model.rho.fs();
  const FunctionSpace& wt = model.theta.fs();
  std::vector<std::array<r_def, 3>> nodes;
  for (int df = 0; df < w3.ndf(); ++df) nodes.push_back(w3.nodal_coords(df));
  const auto basis_3 = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), w3.basis_at(nodes, false));
  const auto basis_t = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), wt.basis_at(nodes, false));
  const HostData rho = host_copy(model.rho), exner = host_copy(model.exner), theta = host_copy(model.theta);
  const HostData gas = host_copy(model.moist_dyn[gas_law]);
  const r_def exponent = (1.0 - s.kappa) / s.kappa;

  for (int cell = 0; cell < w3.mesh().last_edge_cell(); ++cell)
    for (int k = 0; k < w3.nlayers(); ++k)
      for (int df = 0; df < w3.ndf(); ++df) {
        r_def exner_cell = 0.0;
        for (int df3 = 0; df3 < w3.ndf(); ++df3)
          exner_cell = exner_cell + exner(w3.dofmap_host(cell, df3) + k) * basis_3(0, df3, df);
        r_def theta_vd_cell = 0.0;
        for (int dft = 0; dft < wt.ndf(); ++dft) {
          const int i = wt.dofmap_host(cell, dft) + k;
          theta_vd_cell = theta_vd_cell + (theta(i) * gas(i)) * basis_t(0, dft, df);
        }
        rho(w3.dofmap_host(cell, df) + k) = (s.p_zero * std::pow(exner_cell, exponent)) / (s.rd * theta_vd_cell);
      }
  store(model.rho, rho);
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
  const FunctionSpace& wt = model.theta.fs();
  const HostData gas = host_copy(model.moist_dyn[gas_law]), tot = host_copy(model.moist_dyn[total_mass]);
  std::array<HostData, nummr> mr;
  for (int i = 0; i < nummr; ++i) mr[i] = host_copy(mr_in[i]);
  const r_def recip_epsilon = gas_constant_h2o / s.rd;
  for (int cell = 0; cell < wt.mesh().last_edge_cell(); ++cell)
    for (int k = 0; k < wt.nlayers(); ++k)
      for (int df = 0; df < wt.ndf(); ++df) {
        const int i = wt.dofmap_host(cell, df) + k;
        gas(i) = 1.0 + recip_epsilon * mr[imr_v](i);  // moist_dyn_gas_code
        tot(i) = 1.0 + mr[imr_v](i) + mr[imr_cl](i) + mr[imr_r](i) + mr[imr_s](i) + mr[imr_g](i) +
                 mr[imr_ci](i);  // moist_dyn_mass_code
      }
  store(model.moist_dyn[gas_law], gas);
  store(model.moist_dyn[total_mass], tot);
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
  bring_coordinates_up_to_date(model.coordinates);
  const FunctionSpace& wt = model.theta.fs();
  const NodalCoordinates nodes(model.coordinates, wt);
  std::array<HostData, nummr> mr;
  for (int i = 0; i < nummr; ++i) mr[i] = host_copy(model.mr[i]);
  for (int cell = 0; cell < wt.mesh().last_edge_cell(); ++cell) {
    const int m = wt.dofmap_host(cell, 0);
    for (int k = 0; k < wt.nlayers(); ++k) {
      r_def xyz[3];
      nodes.xyz(cell, k, 1, xyz);
      const int top = wt.dofmap_host(cell, 1) + k;
      for (int i = 0; i < nummr; ++i) mr[i](top) = 0.0;
      mr[imr_v](top) = idealised::analytic_moisture(s.gw, xyz);
    }
    mr[imr_v](m) = mr[imr_v](m + 1);
    for (int i = 1; i < nummr; ++i) mr[i](m) = 0.0;
  }
  for (int i = 0; i < nummr; ++i) store(model.mr[i], mr[i]);
  if (std::getenv("LFRIC_DUMP_NP1")) {
    std::FILE* out = std::fopen("port_mr_init.bin", "wb");
    std::fwrite(mr[imr_v].data(), sizeof(r_def), wt.last_dof_owned(), out);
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
void initial_mr_saturated(Model& model, const std::array<Field, nummr>& mr_out) {
  const Settings& s = model.settings;
  bring_coordinates_up_to_date(model.coordinates);
  const FunctionSpace& wt = model.theta.fs();
  const NodalCoordinates nodes(model.coordinates, wt);
  const r_def recip_epsilon = gas_constant_h2o / s.rd;
  const FunctionSpace& w3 = model.exner.fs();
  const HostData theta = host_copy(model.theta), exner = host_copy(model.exner);
  std::array<HostData, nummr> mr;
  for (int i = 0; i < nummr; ++i) mr[i] = host_copy(mr_out[i]);
  const int nlayers = wt.nlayers();
  for (int cell = 0; cell < wt.mesh().last_edge_cell(); ++cell) {
    const int m3 = w3.dofmap_host(cell, 0);
    for (int k = 0; k < nlayers; ++k) {
      r_def exner_at_dof;
      if (k == nlayers - 1)
        exner_at_dof = exner(m3 + k) * std::sqrt(exner(m3 + k) / exner(m3 + k - 1));
      else
        exner_at_dof = 0.5 * (exner(m3 + k) + exner(m3 + k + 1));
      const int top = wt.dofmap_host(cell, 1) + k;
      const r_def temperature = theta(top) * exner_at_dof;
      const r_def pressure = s.p_zero * idealised::fortran_real_pow(exner_at_dof, 1.0 / s.kappa);
      for (int i = 0; i < nummr; ++i) mr[i](top) = 0.0;
      const r_def mr_sat = qsaturation(temperature, 0.01 * pressure);
      if (s.gw.grabowski_clark) {
        r_def xyz[3];
        nodes.xyz(cell, k, 1, xyz);
        mr[imr_v](top) = idealised::grabowski_clark_moisture(xyz, mr_sat, recip_epsilon);
      } else {
        mr[imr_v](top) = 0.99 * mr_sat;  // just under saturation
      }
    }
    const int m = wt.dofmap_host(cell, 0);
    mr[imr_v](m) = mr[imr_v](m + 1);
    for (int i = 1; i < nummr; ++i) mr[i](m) = 0.0;
  }
  for (int i = 0; i < nummr; ++i) store(mr_out[i], mr[i]);
}

// Port of theta_e_kernel: the wet equivalent potential temperature.
void theta_e(Model& model, const Field& theta_e_out, const Field& exner_at_wt, const r_def cpv, const r_def cpl) {
  const Settings& s = model.settings;
  const auto te = theta_e_out.data();
  const kernels::ConstData th = model.theta.data(), ex = exner_at_wt.data(), mv = model.mr[imr_v].data(),
                           mcl = model.mr[imr_cl].data();
  const r_def cpd = s.cp, rd = s.rd, p_zero = s.p_zero, recip_epsilon = gas_constant_h2o / s.rd;
  psy::for_each_dof(
      "theta_e", theta_e_out.fs().last_dof_annexed(), KOKKOS_LAMBDA(const int df) {
        const r_def ref_temperature = 273.15, latent_heat_h2o_condensation = 2.501e6;
        const r_def temperature = th(df) * ex(df);
        const r_def pressure = p_zero * idealised::fortran_real_pow(ex(df), cpd / rd);
        const r_def dry_pressure = pressure / (1.0 + recip_epsilon * mv(df));
        const r_def lv = latent_heat_h2o_condensation - (cpl - cpv) * (temperature - ref_temperature);
        const r_def kappa = rd / (cpd + cpl * (mv(df) + mcl(df)));
        te(df) = temperature * idealised::fortran_real_pow(dry_pressure / p_zero, -kappa) *
                 Kokkos::exp((lv * mv(df)) / (temperature * (cpd + cpl * (mv(df) + mcl(df)))));
      });
  theta_e_out.set_dirty();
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
  const auto rh = rel_hum.data();
  const kernels::ConstData th = model.theta.data(), ex = exner_at_wt.data(), mv = model.mr[imr_v].data();
  const r_def kappa = s.kappa, p_zero = s.p_zero, recip_epsilon = gas_constant_h2o / s.rd;
  psy::for_each_dof(
      "relative_humidity", rel_hum.fs().last_dof_annexed(), KOKKOS_LAMBDA(const int df) {
        const r_def temperature = th(df) * ex(df);
        const r_def pressure = p_zero * idealised::fortran_real_pow(ex(df), 1.0 / kappa);
        const r_def mr_sat = qsaturation(temperature, 0.01 * pressure);
        rh(df) = mv(df) / mr_sat * (1.0 + mr_sat * recip_epsilon) / (1.0 + mv(df) * recip_epsilon);
      });
  rel_hum.set_dirty();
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
  const auto g = ops::make_geometry(model.coordinates);
  const kernels::QuadratureViews& q = model.constants->quadrature();
  const FunctionSpace& fs = r_u.fs();
  const kernels::Basis basis = fs.basis_at(q.points, false);
  const kernels::Basis basis_chi = model.coordinates.chi[0].fs().basis_at(q.points, false);
  const kernels::Basis diff_basis_chi = model.coordinates.chi[0].fs().basis_at(q.points, true);
  const auto rhs = r_u.data();
  const kernels::Dofmap map = fs.dofmap();
  const int nlayers = fs.nlayers(), ndf = fs.ndf(), nqp_h = q.nqp_h, nqp_v = q.nqp_v;
  const auto wh = q.wqp_h, wv = q.wqp_v;
  const r_def u_east = s.wind_u, u_north = s.wind_v;
  const bool baroclinic = s.wind_profile == "deep_baroclinic_steady" || s.wind_profile == "deep_baroclinic_perturbed";
  const bool sbr_alt = s.wind_profile == "solid_body_rotation_alt";
  const bool dcmip301 = s.wind_profile == "dcmip301";
  const bool planar = !fs.mesh().is_spherical();
  if (planar && s.wind_profile != "constant_uv" && s.wind_profile != "none")
    throw std::runtime_error("gungho_model port: on a plane only the constant_uv wind is ported");
  const idealised::GravityWaveTest gw = s.gw;
  psy::for_each_cell_coloured(
      "initial_u", fs.mesh(), fs.mesh().last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        const int ipanel = static_cast<int>(g.panel_id(g.map_pid(cell, 0)));
        r_def chi1_e[kernels::max_ndf_chi], chi2_e[kernels::max_ndf_chi], chi3_e[kernels::max_ndf_chi];
        for (int k = 0; k < nlayers; ++k) {
          kernels::gather_chi(g, cell, k, chi1_e, chi2_e, chi3_e);
          for (int qp2 = 0; qp2 < nqp_v; ++qp2)
            for (int qp1 = 0; qp1 < nqp_h; ++qp1) {
              const int p = qp1 + qp2 * nqp_h;
              r_def jac[3][3], dj;
              coords::quadrature_coordinate_jacobian(g.transform, g.ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, basis_chi,
                                                    diff_basis_chi, p, jac, dj);
              r_def c[3] = {0.0, 0.0, 0.0};
              for (int df = 0; df < g.ndf_chi; ++df) {
                c[0] = c[0] + chi1_e[df] * basis_chi(0, df, p);
                c[1] = c[1] + chi2_e[df] * basis_chi(0, df, p);
                c[2] = c[2] + chi3_e[df] * basis_chi(0, df, p);
              }
              r_def lon, lat, r;
              kernels::chi2llr(g.transform, c[0], c[1], c[2], ipanel, lon, lat, r);
              // analytic_wind: 'constant_uv' or 'deep_baroclinic_steady'
              r_def u_spherical[3] = {u_east, u_north, 0.0};
              if (sbr_alt) idealised::sbr_alt_wind(gw, lon, lat, r, u_spherical[0], u_spherical[1]);
              if (dcmip301) idealised::sbr_alt_wind(gw, lon, lat, r, u_spherical[0], u_spherical[1], true);
              if (baroclinic) {
                const idealised::BaroclinicState b = idealised::deep_baroclinic_wave(gw, lon, lat, r - gw.scaled_radius);
                u_spherical[0] = b.u;
                u_spherical[1] = b.v;
                u_spherical[2] = b.w;
              }
              r_def u_physical[3];
              if (planar) {  // the wind is Cartesian already
                u_physical[0] = u_east;
                u_physical[1] = u_north;
                u_physical[2] = 0.0;
              } else {
                kernels::sphere2cart_vector(u_spherical, lon, lat, u_physical);
              }
              for (int df = 0; df < ndf; ++df) {
                r_def integrand = 0.0;
                for (int i = 0; i < 3; ++i) {
                  r_def ju = 0.0;
                  for (int j = 0; j < 3; ++j) ju = coords::matmul_step(ju, jac[i][j], basis(j, df, p));
                  integrand = integrand + ju * u_physical[i];
                }
                const int i = map(cell, df) + k;
                rhs(i) = rhs(i) + wh(qp1) * wv(qp2) * integrand;
              }
            }
        }
      });
  r_u.set_dirty();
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
    ops::compute_coriolis_matrix(model.coriolis, model.coordinates, model.settings.gw.scaled_omega,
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

void initialise(const std::string& /*program_name*/, Model& model) {
  const Settings& s = model.settings;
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

  // Orography: a flat surface or an analytic mountain. The surface altitude
  // field is only read from ancillary files, so here it is zero.
  const bool orography = s.orog_init_option == "analytic";
  if (!orography && s.orog_init_option != "none")
    throw std::runtime_error("gungho_model port: orography option '" + s.orog_init_option + "' is not ported");
  log_event("Initialise surface altitude: Create surface altitude.");
  if (orography)
    log_event(s.orog_profile == "bell"     ? "set_orography_bell_spherical: Set analytic orography type to Spherical bell-shaped mountain."
              : s.orog_profile == "schar"  ? "set_orography_schar_cartesian: Set analytic orography type to Cartesian Schar mountain."
              : s.orog_profile == "agnesi" ? "set_orography_agnesi_cartesian: Set analytic orography type to Cartesian Agnesi mountain."
                                           : "set_orography_dcmip200_spherical: Set analytic orography type to spherical dcmip200 mountain.");
  else
    log_event("Initialise surface altitude: No initialisation option set for orography.");
  log_event("Min/max srf_alt_w3 = " + fortran_e(0.0, 16, 8) + fortran_e(0.0, 16, 8));
  log_event("Min/max srf_alt_w0 = " + fortran_e(0.0, 16, 8) + fortran_e(0.0, 16, 8));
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
    }
  }
  // Every mesh: prime, shifted, then the multigrid chain.
  std::vector<const Coordinates*> all_coordinates = {&model.coordinates};
  if (model.shifted) all_coordinates.push_back(&model.shifted->coordinates);
  for (auto& level : model.coarse_levels) all_coordinates.push_back(&level->coordinates);
  for (const Coordinates* cp : all_coordinates) {
    const Coordinates& c = *cp;
    if (orography) {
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
  if (s.gw.bryan_fritsch) {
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
  if (s.perturb_init) {
    log_event("Gungho: Applying initial perturbation to theta");
    random_perturb_field(model.theta, s.perturb_magnitude, s.perturb_seed);
  }
  // The wind is the projection of an analytic profile; for 'none' that is the
  // solution of a mass-matrix system with a zero right-hand side.
  builtins::setval_c(model.u, 0.0);
  if (s.smp_init_wind && s.wind_profile == "pw_linear") {
    sample_init_u(model);
  } else if (s.smp_init_wind) {
    // sample_initial_u_kernel: u0 dA on the x faces, -v0 dA on the y faces.
    const Field da = compute_da_at_w2(model);
    ops::exchange_if_dirty(da);
    const auto u = model.u.data();
    const kernels::ConstData a = da.data();
    const kernels::Dofmap map = model.u.fs().dofmap();
    const int nlayers = model.u.fs().nlayers();
    const r_def u0 = s.wind_u, v0 = s.wind_v;
    psy::for_each_cell_coloured(
        "sample_initial_u", model.u.fs().mesh(), model.u.fs().mesh().last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
          for (int k = 0; k < nlayers; ++k) {
            u(map(cell, 0) + k) = u0 * a(map(cell, 0) + k);
            u(map(cell, 2) + k) = u0 * a(map(cell, 2) + k);
            u(map(cell, 1) + k) = -v0 * a(map(cell, 1) + k);
            u(map(cell, 3) + k) = -v0 * a(map(cell, 3) + k);
            u(map(cell, 4) + k) = 0.0;
            u(map(cell, 5) + k) = 0.0;
          }
        });
    model.u.set_dirty();
  } else {
  log_event("Initialise u with projection");
  if (s.wind_profile == "constant_uv" || s.wind_profile == "deep_baroclinic_steady" ||
      s.wind_profile == "deep_baroclinic_perturbed" || s.wind_profile == "solid_body_rotation_alt" ||
      s.wind_profile == "dcmip301")
    init_u_by_projection(model);
  }
  log_event("Gungho: Initialised prognostic fields");
  if (s.use_physics) initialise_physics(model);
  if (s.lam.on) {
    if (s.method != "semi_implicit")
      throw std::runtime_error("gungho_model port: limited-area models are ported for the semi-implicit stepper only");
    lam_initialise(model);
  }

  if (s.method == "rk") model.timestep_method = std::make_unique<RkTimestep>(model);
  if (s.method == "semi_implicit") model.timestep_method = make_semi_implicit_timestep(model);
  if (s.method == "tr_bdf2") model.timestep_method = make_tr_bdf2_timestep(model);
  initialise_output(model);
  if (s.use_physics && s.physics.write_conservation_diag) conservation_algorithm(model);
}

void step(const std::string& /*program_name*/, Model& model, const int timestep) {
  advance_output(model, timestep);
  log_event("Start of timestep " + std::to_string(timestep));
  model.timestep = timestep;
  // With no_timestepping the prognostic fields are not evolved.
  if (model.timestep_method) model.timestep_method->step(model);
  const Settings& s = model.settings;
  if (s.use_physics && s.physics.write_conservation_diag) {
    // gungho_step: the budgets after the step, and the wind and theta ranges.
    conservation_algorithm(model);
    log_field_minmax(LogLevel::Info, " u", model.u);
    log_field_minmax(LogLevel::Info, "theta", model.theta);
  }
  log_event("End of timestep " + std::to_string(timestep));
  write_diagnostics(model, timestep);
}

void finalise(const std::string& program_name, Model& model) {
  std::vector<std::pair<Field, std::string>> fields = {{model.rho, "rho"}, {model.theta, "theta"}, {model.u, "u"}};
  if (model.settings.moisture_formulation != "dry")
    for (int i = 0; i < nummr; ++i) fields.push_back({model.mr[i], "mr" + std::to_string(i + 1)});
  checksum_alg(program_name, fields);
  model.timestep_method.reset();
  finalise_output(model);
}

}  // namespace gungho_model
