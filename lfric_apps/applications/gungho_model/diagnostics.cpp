// Diagnostic output of gungho_model: ports of gungho_diagnostics_driver_mod,
// diagnostics_io_mod's write_scalar_diagnostic and write_vector_diagnostic
// (XIOS branch), split_wind_alg and diagnostics_calc_mod's divergence
// diagnostic, for the dry dynamical core without physics. The fields go to
// an lfric::io::Output (XIOS).
#include <Kokkos_Core.hpp>

#include <cmath>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <vector>

#include "applications/gungho_model/ancil.hpp"
#include "applications/gungho_model/atm_physics.hpp"
#include "applications/gungho_model/checkpoint.hpp"
#include "applications/gungho_model/diagnostic_requests.hpp"
#include "applications/gungho_model/energy_correction.hpp"
#include "applications/gungho_model/ffsl.hpp"
#include "applications/gungho_model/ffsl_kernels.hpp"
#include "applications/gungho_model/gungho_model.hpp"
#include "applications/gungho_model/physics.hpp"
#include "applications/gungho_model/physics_kernels.hpp"
#include "applications/gungho_model/transport_kernels.hpp"
#include "infrastructure/invoke.hpp"
#include "support/fortran_format.hpp"
#include "infrastructure/log.hpp"
#include "infrastructure/namelist.hpp"
#include "components/lfric-xios/output.hpp"
#include "components/science/builtins.hpp"
#include "components/science/coordinates.hpp"
#include "science/gungho/dynamics.hpp"
#include "components/science/operators.hpp"

namespace gungho_model {

using namespace lfric;

// Port of split_wind_alg for a W2 wind in native coordinates (lowest order):
// the eastward and northward wind at the horizontal faces and the upward
// wind at the Wtheta points.
void split_wind(Model& model, const Field& u1, const Field& u2, const Field& u3, const Field& wind) {
  const Coordinates& c = model.coordinates;
  // On a plane (native_jacobian) the Jacobian is the reference one and the
  // Cartesian components are already the physical ones.
  const bool planar = !wind.fs().mesh().is_spherical();
  if ((c.transform.xyz && !planar) || c.transform.to_stretch)
    throw std::runtime_error("gungho_model port: wind diagnostics are ported for native coordinates only");
  if (wind.fs().kind() != FsKind::W2 || wind.fs().element_order_h() != 0 || wind.fs().element_order_v() != 0)
    throw std::runtime_error("gungho_model port: wind diagnostics are ported for a lowest-order W2 wind only");
  std::array<Field, 3> physical_wind, physical_chi;
  for (int i = 0; i < 3; ++i) {
    physical_wind[i] = Field(wind.fs_ptr(), "physical_wind");
    physical_chi[i] = Field(wind.fs_ptr(), "physical_chi");
    builtins::setval_c(physical_wind[i], 0.0);
  }
  const Field w2_rmultiplicity = w2_rmultiplicity_fv(model);
  builtins::setval_c(u1, 0.0);
  builtins::setval_c(u2, 0.0);
  builtins::setval_c(u3, 0.0);
  psy::invoke(phys::nodal_xyz_coordinates_kernel{c.transform}, physical_chi, c.chi, c.panel_id);
  // (the optimised conversion: native coordinates, lowest order)
  psy::invoke(transport_kernels::convert_hdiv_native_kernel{c.transform, planar}, physical_wind, wind, c.chi,
              c.panel_id);
  for (int i = 0; i < 3; ++i) builtins::inc_X_times_Y(physical_wind[i], w2_rmultiplicity);
  if (!planar) psy::invoke(phys::convert_cart2sphere_vector_kernel{}, physical_wind, physical_chi);
  const FfslMeshConstants& fc = get_ffsl_mesh_constants(model);
  const auto selector_ew = psy::read_only(fc.face_selector_ew, *fc.w3_2d),
             selector_ns = psy::read_only(fc.face_selector_ns, *fc.w3_2d);
  psy::invoke(transport_kernels::extract_w_kernel{}, u3, physical_wind[2]);
  psy::invoke(ffsl_k::extract_uv_kernel{}, u1, physical_wind[0], selector_ew, selector_ns);
  psy::invoke(ffsl_k::extract_uv_kernel{}, u2, physical_wind[1], selector_ew, selector_ns);
}

namespace {

void require_inactive(io::Output& out, const std::vector<std::string>& ids, const std::string& what) {
  for (const std::string& id : ids)
    if (out.in_output_file(id)) throw std::runtime_error("gungho_model port: the " + what + " diagnostic is not ported");
}

// l2_norm_alg: sqrt(f . M f) with the space's lowest-order mass matrix.
r_def l2_norm(Model& model, const Field& f) {
  const Field rhs(f.fs_ptr(), "rhs_field");
  builtins::setval_c(rhs, 0.0);
  ops::matrix_vector(rhs, f, model.constants->mass_matrix(f.fs().kind()));
  return std::sqrt(builtins::X_innerproduct_Y(rhs, f));
}

}  // namespace

void initialise_io(Model& model) {
  const Config::Io& io = model.config.io;
  if (!io.use_xios_io) return;
  refuse_unported_diagnostics(model.config_path, model.config, model.settings.dt, model.settings.use_physics && model.settings.physics.um_physics);
  io::XiosSetup s;
  s.client_id = "gungho_model";
  s.context_id = "gungho_atm";
  s.calendar_type = model.config.time.calendar_type;
  s.calendar_origin = model.config.time.calendar_origin;
  s.calendar_start = model.config.time.calendar_start;
  s.seconds_per_step = model.settings.dt;
  s.first_step = model.config.time.timestep_start;
  s.file_convention = io.file_convention;
  s.initial_file = !io.checkpoint_read;
  if (io.write_diag) s.diag_files = io.diag_active_files;
  s.diagnostic_frequency = io.diagnostic_frequency;
  s.diag_always_on_sampling = io.diag_always_on_sampling;
  checkpoint_setup_output(model, s);
  checkpoint_setup_input(model, s);
  // gungho_setup_io's dump-reading context information: the start dump (init_option fd_start_dump) unless restarting
  // from a checkpoint, and always for the surface altitude of orog_init_option start_dump; its fields are those of the
  // XML's read_lfric_fd_dump. (ancil_option start_dump is not ported: the settings stop the run.)
  if ((model.settings.start_dump.on && !io.checkpoint_read) || model.settings.orog_init_option == "start_dump") {
    std::string path = model.settings.start_dump.path;
    if (path.size() > 3 && path.compare(path.size() - 3, 3, ".nc") == 0) path.resize(path.size() - 3);
    s.read_files.push_back({"read_lfric_fd_dump", path, -999, "", false});
  }
  if (model.settings.use_physics && model.settings.physics.um_physics)
    ancil::add_ancil_read_files(model, NamelistFile(model.config_path), s.read_files);
  // the IAU files: the analysis increments, the perturbation increments (iau_use_pertinc), the land-surface and SST increments
  const auto& iau = model.settings.iau;
  if (iau.on) {
    s.read_files.push_back({"iau", iau.path, -999, "", false});
    if (iau.use_pertinc) s.read_files.push_back({"iau_pert", iau.pert_path, -999, "", false});
  }
  if (iau.surf) s.read_files.push_back({"iau_surf", iau.surf_path, -999, "", false});
  if (iau.sst) s.read_files.push_back({"iau_sst", iau.sst_path, -999, "", false});
  // the LBC file (lbc_option um2lfric_file; gungho_file is not ported)
  if (model.settings.lam.lbc_option == "um2lfric_file")
    s.read_files.push_back({"lbc", model.settings.lam.lbc_directory + "/" + model.settings.lam.lbc_filename, -999, "", false});
  // the nudging file (theta and wind forcing nudging), on the nudging mesh's domains with coarse nudging
  if (model.nudging_level) s.extra_meshes.push_back({model.settings.nudging.mesh_name, &model.nudging_level->meshes, &model.nudging_level->coordinates});
  // (the aerosol mesh's domains: its ancillaries and checkpoint fields)
  if (model.aerosol_level && !(model.nudging_level && model.settings.nudging.mesh_name == model.settings.aerosol_mesh.mesh_name))
    s.extra_meshes.push_back({model.settings.aerosol_mesh.mesh_name, &model.aerosol_level->meshes, &model.aerosol_level->coordinates});
  if (model.settings.nudging.on)
    s.read_files.push_back({"nudging", model.settings.nudging.directory + "/" + model.settings.nudging.filename, -999, "", false});
  // A planar mesh: with no diagnostic output requested (write_diag off, or on with no
  // diagnostic file active, as the flexchem case needs: its chemistry fields write only when write_diag is on), no
  // checkpoint to write and no file to read, there is nothing for it to do.
  if (!((io.write_diag && !io.diag_active_files.empty()) || io.checkpoint_write || !s.read_files.empty() ||
        model.meshes.prime->is_spherical()))
    return;
  if (model.config.time.calendar != "timestep")
    throw std::runtime_error("gungho_model port: only the timestep calendar is ported");
  // gungho_model_mod's before_context_close, with physics: the multidata axis sizes (basic_initialisations sets what they
  // depend on).
  if (model.settings.use_physics && model.settings.physics.um_physics) {
    const NamelistFile nml(model.config_path);
    AtmPhysics::basic_initialisations(nml, model.fs(FsKind::W3)->ncell());
    s.axis_dimensions = AtmPhysics::multidata_axis_dimensions(nml, model.meshes.prime->nlayers());
    for (const AtmPhysics::ZoomAxis& z : AtmPhysics::multidata_zoom_axes(nml)) s.zoom_axes.push_back({z.id, z.begin, z.n});
  }
  // sync_time_dimensions
  ancil::add_time_dimensions(model, NamelistFile(model.config_path), s.axis_dimensions);
  // the multidata axis nudging_levels (get_multidata_field_dimension: num_ref_data_levels)
  if (model.settings.nudging.on) s.axis_dimensions.push_back({"nudging_levels", model.settings.nudging.num_ref_data_levels});
  model.output = io::make_xios_output(s, model.meshes, model.spaces, model.coordinates);
}

void initialise_output(Model& model) {
  const Config::Io& io = model.config.io;
  // write_initial_output: at the initialisation the Fortran's clock stands at the first step already, so XIOS's calendar goes to 1 here and to 1
  // again in the first step. (At 0 XIOS takes the fields and never makes the file.)
  if (model.output) model.output->advance(1);
  if (io.write_initial && io.write_diag) write_diagnostics(model, 0);
}

void advance_output(Model& model, const int timestep) {
  if (model.output) model.output->advance(timestep - model.config.time.timestep_start + 1);
}

// Port of gungho_diagnostics_driver (no physics, dry, global). With XIOS the
// fields are written; without it LFRic writes nodal text files (.m), which
// the port does not, but the logged norms are still computed. Timestep 0 is
// the initial state.
void write_diagnostics(Model& model, const int timestep) {
  const Config::Io& io = model.config.io;
  if (!io.write_diag) return;
  const bool init = timestep == 0;
  if (!init && timestep % io.diagnostic_frequency != 0) return;
  io::Output* out = model.output.get();
  const std::string prefix = init ? "init_" : "";
  // diagnostic_to_be_sampled: always true without XIOS; with XIOS but no output made (no diagnostic file active), never.
  const auto sampled = [&](const std::string& id) { return out == nullptr ? !io.use_xios_io : out->is_active(id); };
  const auto write = [&](const std::string& id, const Field& f) {
    if (out && out->is_active(prefix + id)) out->write(prefix + id, f);
  };
  log_event("Gungho: writing diagnostic output", LogLevel::Debug);
  write("rho", model.rho);
  write("theta", model.theta);
  write("exner", model.exner);
  // (what follows is written only when a file takes it)
  const auto write_requested = [&](const std::string& id, const Field& f) {
    if (out && out->field_valid(prefix + id) && out->in_output_file(prefix + id)) out->write(prefix + id, f);
  };
  if (model.k_h == 0 && model.k_v == 0) {  // (get_height_fe is get_height_fv at the lowest order)
    write_requested("height_w3", model.height_w3);
    write_requested("height_wth", model.height_wth);
  } else if (out) {
    require_inactive(*out, {prefix + "height_w3", prefix + "height_wth"}, "height");
  }
  if (init && model.physics) write_requested("area_at_msl", get_da_msl_proj(model));
  if (model.settings.moisture_formulation != "dry") {
    static const char* const mr_names[nummr] = {"m_v", "m_cl", "m_r", "m_s", "m_g", "m_ci"};
    for (int i = 0; i < nummr; ++i) write_requested(mr_names[i], model.mr[i]);
  }
  if (!init && model.atm) model.atm->write_derived_fields();
  if (out) {
    require_inactive(*out, {prefix + "height_w0", prefix + "height_w2h"}, "height");
    // write_vector_diagnostic('u'). On a copy: split_wind exchanges its
    // input's halos, and exchanging the prognostic wind would replace this
    // process's annexed values with the owners' copies (Finding 12),
    // changing the divergence computed below.
    const Field temp_field(model.u.fs_ptr(), "temp_field");
    builtins::setval_X(temp_field, model.u);
    const Field u1(model.fs(FsKind::W2H), "u1_wind"), u2(model.fs(FsKind::W2H), "u2_wind"),
        u3(model.fs(FsKind::Wtheta), "u3_wind");
    split_wind(model, u1, u2, u3, temp_field);
    write("u_in_w2h", u1);
    write("v_in_w2h", u2);
    write("w_in_wth", u3);
    require_inactive(*out, {"xi1", "xi2", "xi3", "init_xi1", "init_xi2", "init_xi3"}, "vorticity");
    require_inactive(*out, {"potential_vorticity", "init_potential_vorticity"}, "potential vorticity");
  }
  // (Without XIOS the Fortran also writes the wind, vorticity and potential
  // vorticity as nodal files; they log nothing and are not ported.)

  // write_divergence_diagnostic
  if (sampled("divergence") || sampled("init_divergence")) {
    const Field div(model.fs(FsKind::W3), "divergence");
    ops::dg_matrix_vector(div, model.u, model.constants->im3_div());
    log_event("L2 of divergence =" + fortran_e(l2_norm(model, div), 16, 8));
    write("divergence", div);
  }
  // write_hydbal_diagnostic (debug log level only)
  if (Logger::instance().at_level(LogLevel::Debug)) {
    const Field hyd(model.fs(FsKind::W2V), "hyd_imbal");
    builtins::setval_c(hyd, 0.0);
    const ops::ThermodynamicState thermo{model.exner, model.theta, model.moist_dyn[gas_law], model.moist_dyn[total_mass]};
    ops::hydrostatic(hyd, thermo, get_geopotential(model), model.settings.cp, model.constants->quadrature());
    ops::enforce_bc(hyd);
    log_event("L2 of hydrostatic imbalance =" + fortran_e(l2_norm(model, hyd), 16, 8), LogLevel::Debug);
  }
}

void finalise_output(Model& model) {
  if (model.output) model.output->finalise();
  model.output.reset();
}

}  // namespace gungho_model
