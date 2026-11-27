#include "apps/simple_diffusion/simple_diffusion.hpp"

#include "infrastructure/fortran_format.hpp"
#include "infrastructure/log.hpp"
#include "infrastructure/psy.hpp"
#include "science/algorithms.hpp"
#include "science/builtins.hpp"

namespace simple_diffusion {

using namespace lfric;

namespace {

// Port of simple_diffusion_constants_mod::add_dx_at_w2 and its generated
// invoke_create_dx_at_w2: dx = (cell volume measure) / (face area).
Field create_dx_at_w2(Model& model) {
  log_event("simple_diffusion: creating runtime constants", LogLevel::Trace);
  const Mesh& mesh = *model.meshes.prime;
  const auto w2 = model.spaces.get_fs(model.meshes.prime, 0, 0, FsKind::W2);
  const Field dA_at_w2(w2), detj_at_w2(w2), nodal_multiplicity_w2(w2);
  const Field dx_at_w2(w2, "dx_at_w2_" + std::to_string(mesh.id()));

  const auto& chi = model.coordinates.chi;
  const FunctionSpace& chi_fs = chi[0].fs();
  const int ndf_w2 = w2->ndf();
  const int ndf_chi = chi_fs.ndf();
  if (ndf_chi > kernels::max_ndf_chi) log_event("Coordinate space order is too high for the kernels", LogLevel::Error);

  // The coordinate basis and its derivatives at the W2 nodal points.
  Kokkos::View<r_def***> basis("basis_chi_on_w2", chi_fs.dim_space(), ndf_chi, ndf_w2);
  Kokkos::View<r_def***> diff_basis("diff_basis_chi_on_w2", chi_fs.dim_space_diff(), ndf_chi, ndf_w2);
  {
    auto basis_host = Kokkos::create_mirror_view(basis);
    auto diff_host = Kokkos::create_mirror_view(diff_basis);
    for (int df_nodal = 0; df_nodal < ndf_w2; ++df_nodal)
      for (int df_chi = 0; df_chi < ndf_chi; ++df_chi) {
        const auto value = chi_fs.evaluate_basis(df_chi, w2->nodal_coords(df_nodal));
        for (int d = 0; d < chi_fs.dim_space(); ++d) basis_host(d, df_chi, df_nodal) = value[d];
        const auto diff = chi_fs.evaluate_diff_basis(df_chi, w2->nodal_coords(df_nodal));
        for (int d = 0; d < chi_fs.dim_space_diff(); ++d) diff_host(d, df_chi, df_nodal) = diff[d];
      }
    Kokkos::deep_copy(basis, basis_host);
    Kokkos::deep_copy(diff_basis, diff_host);
  }

  const int nlayers = w2->nlayers();
  const kernels::Dofmap map_w2 = w2->dofmap();
  const kernels::Dofmap map_chi = chi_fs.dofmap();
  const kernels::Dofmap map_pid = model.coordinates.panel_id.fs().dofmap();
  const kernels::Basis basis_c = basis, diff_basis_c = diff_basis;
  const kernels::ConstData chi1 = chi[0].data(), chi2 = chi[1].data(), chi3 = chi[2].data();
  const kernels::ConstData panel_id = model.coordinates.panel_id.data();
  const coords::ChiTransform transform = model.coordinates.transform;
  const kernels::Data dA = dA_at_w2.data(), detj = detj_at_w2.data(), mult = nodal_multiplicity_w2.data();

  builtins::setval_c(dA_at_w2, 0.0);
  builtins::setval_c(detj_at_w2, 0.0);
  builtins::setval_c(nodal_multiplicity_w2, 0.0);

  // The kernels run over the depth-1 halo cells as well, so their inputs
  // must be current there.
  for (const Field& c : chi)
    if (c.is_dirty(1)) c.halo_exchange(1);
  if (model.coordinates.panel_id.is_dirty(1)) model.coordinates.panel_id.halo_exchange(1);

  // All three kernels write to W2 dofs, which neighbouring cells share.
  const int ncells = mesh.last_halo_cell(1);
  psy::for_each_cell_coloured(
      "calc_dA_at_w2", mesh, ncells, KOKKOS_LAMBDA(const int cell) {
        kernels::calc_dA_at_w2_code(cell, nlayers, dA, chi1, chi2, chi3, panel_id, transform, map_w2, ndf_chi, map_chi,
                                    basis_c, diff_basis_c, map_pid);
      });
  dA_at_w2.set_dirty();
  psy::for_each_cell_coloured(
      "calc_detj_at_w2", mesh, ncells, KOKKOS_LAMBDA(const int cell) {
        kernels::calc_detj_at_w2_code(cell, nlayers, detj, chi1, chi2, chi3, panel_id, transform, ndf_w2, map_w2,
                                      ndf_chi, map_chi, basis_c, diff_basis_c, map_pid);
      });
  detj_at_w2.set_dirty();
  psy::for_each_cell_coloured(
      "multiplicity", mesh, ncells,
      KOKKOS_LAMBDA(const int cell) { kernels::multiplicity_code(cell, nlayers, mult, ndf_w2, map_w2); });
  nodal_multiplicity_w2.set_dirty();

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

// Port of simple_diffusion_alg and its generated invoke_compute_diffusion.
void simple_diffusion_alg(Model& model, Field& field_in) {
  log_event("simple_diffusion: Running algorithm", LogLevel::Trace);
  const r_def visc_val = 100000.0;
  const int stencil_depth = 1;

  const auto wtheta = field_in.fs_ptr();
  const Mesh& mesh = wtheta->mesh();
  const Field dfield_in(wtheta), visc(wtheta);

  builtins::setval_c(visc, visc_val);
  builtins::setval_c(dfield_in, 0.0);

  // The stencil reads neighbouring columns, which may belong to another process.
  if (field_in.is_dirty(stencil_depth)) field_in.halo_exchange(stencil_depth);

  const int nlayers = wtheta->nlayers();
  const StencilDofmap& st = wtheta->stencil_cross(stencil_depth);
  const Kokkos::View<const int***> stencil = st.dofmap;
  const Kokkos::View<const int*> stencil_size = st.local_size;
  const kernels::Dofmap map_wt = wtheta->dofmap();
  const kernels::Dofmap map_w2 = model.dx_at_w2.fs().dofmap();
  const kernels::Data theta_inc = dfield_in.data();
  const kernels::ConstData theta_n = field_in.data(), visc_h = visc.data(), dx = model.dx_at_w2.data();

  // The kernel writes only to its own column of Wtheta, so every cell can
  // run at once.
  psy::for_each_cell(
      "tracer_tutorial_diff", mesh.last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        tracer_tutorial_diff_code(cell, nlayers, theta_inc, theta_n, stencil_size(cell), stencil, visc_h, dx, map_wt,
                                  map_w2);
      });
  dfield_in.set_dirty();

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
