#include "applications/simple_diffusion/simple_diffusion.hpp"

#include "support/fortran_format.hpp"
#include "infrastructure/log.hpp"
#include "infrastructure/invoke.hpp"
#include "components/science/algorithms.hpp"
#include "components/science/builtins.hpp"

namespace simple_diffusion {

using namespace lfric;

namespace {

// Port of simple_diffusion_constants_mod::add_dx_at_w2 and its invoke
// (invoke_create_dx_at_w2): dx = (cell volume measure) / (face area).
Field create_dx_at_w2(Model& model) {
  log_event("simple_diffusion: creating runtime constants", LogLevel::Trace);
  const Mesh& mesh = *model.meshes.prime;
  const auto w2 = model.spaces.get_fs(model.meshes.prime, 0, 0, FsKind::W2);
  const Field dA_at_w2(w2), detj_at_w2(w2), nodal_multiplicity_w2(w2);
  const Field dx_at_w2(w2, "dx_at_w2_" + std::to_string(mesh.id()));
  const Coordinates& c = model.coordinates;
  if (c.chi[0].fs().ndf() > kernels::max_ndf_chi)
    log_event("Coordinate space order is too high for the kernels", LogLevel::Error);

  builtins::setval_c(dA_at_w2, 0.0);
  builtins::setval_c(detj_at_w2, 0.0);
  builtins::setval_c(nodal_multiplicity_w2, 0.0);
  psy::invoke(kernels::calc_dA_at_w2_kernel{c.transform}, dA_at_w2, c.chi, c.panel_id);
  psy::invoke(kernels::calc_detj_at_w2_kernel{c.transform}, detj_at_w2, c.chi, c.panel_id);
  psy::invoke(kernels::multiplicity_kernel{}, nodal_multiplicity_w2);
  builtins::inc_X_divideby_Y(detj_at_w2, nodal_multiplicity_w2);
  builtins::X_divideby_Y(dx_at_w2, detj_at_w2, dA_at_w2);

  if (Logger::instance().at_level(LogLevel::Debug)) {
    // Fingerprints of the geometry, for comparing builds and configurations.
    log_event("dA_at_w2 sum of squares = " + fortran_z16(builtins::X_innerproduct_X(dA_at_w2, psy::host_accessible)), LogLevel::Debug);
    log_event("dx_at_w2 sum of squares = " + fortran_z16(builtins::X_innerproduct_X(dx_at_w2, psy::host_accessible)), LogLevel::Debug);
  }
  log_event("simple_diffusion: runtime constants created", LogLevel::Trace);
  return dx_at_w2;
}

// Port of simple_diffusion_alg and its invoke (invoke_compute_diffusion).
void simple_diffusion_alg(Model& model, Field& field_in) {
  log_event("simple_diffusion: Running algorithm", LogLevel::Trace);
  const r_def visc_val = 100000.0;
  const int stencil_depth = 1;
  const Field dfield_in(field_in.fs_ptr()), visc(field_in.fs_ptr());

  builtins::setval_c(visc, visc_val);
  builtins::setval_c(dfield_in, 0.0);
  psy::invoke(tracer_tutorial_diff_kernel{}, dfield_in, psy::stencil(field_in, stencil_depth), visc, model.dx_at_w2);

  log_field_minmax(LogLevel::Info, "dfield_in", dfield_in);
  log_field_minmax(LogLevel::Info, "field_in", field_in);

  builtins::inc_X_plus_Y(field_in, dfield_in);
  log_event("simple_diffusion: finished algorithm", LogLevel::Trace);
}

}  // namespace

void initialise(const std::string& /*program_name*/, Model& model) {
  const int stencil_depth = 1;
  model.meshes = init_mesh(model.config, stencil_depth);
  model.coordinates = init_fem(model.config, model.meshes, model.spaces);

  // init_simple_diffusion
  log_event("simple_diffusion: Initialising miniapp ...", LogLevel::Trace);
  const auto wtheta = model.spaces.get_fs(model.meshes.prime, model.config.finite_element.element_order_h,
                                          model.config.finite_element.element_order_v, FsKind::Wtheta);
  model.diffusion_field = Field(wtheta, "diffusion_field");
  assign_field_random_range(model.diffusion_field, 280.0, 330.0, model.rng);
  model.dx_at_w2 = create_dx_at_w2(model);
  log_event("simple_diffusion: Miniapp initialised", LogLevel::Trace);
}

void step(const std::string& program_name, Model& model) {
  log_event(program_name + ": Calculating diffusion");
  simple_diffusion_alg(model, model.diffusion_field);
  if (model.config.io.write_diag)
    log_event(program_name + ": diagnostic file output is not ported; write_diag ignored", LogLevel::Warning);
}

r_def finalise(const std::string& program_name, Model& model) {
  const r_def checksum = checksum_alg(program_name, model.diffusion_field, "simple_diffusion_field_1");
  log_event(program_name + ": Miniapp completed", LogLevel::Trace);
  return checksum;
}

}  // namespace simple_diffusion
