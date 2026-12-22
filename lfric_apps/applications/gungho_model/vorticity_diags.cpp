// Ports of vorticity_diagnostic_alg with compute_vorticity_alg, project_output (galerkin_projection_algorithm) and compute_pv_alg. See vorticity_diags.hpp.
#include "applications/gungho_model/vorticity_diags.hpp"

#include <array>
#include <stdexcept>

#include "applications/gungho_model/momentum.hpp"
#include "applications/gungho_model/sample_field_kernel.hpp"
#include "applications/gungho_model/skeb_kernels.hpp"
#include "applications/gungho_model/vorticity_kernels.hpp"
#include "components/science/builtins.hpp"
#include "components/science/mass_matrix_solver.hpp"
#include "components/science/operators.hpp"
#include "infrastructure/psy.hpp"

namespace gungho_model {

using namespace lfric;

namespace {

void require_lowest_order(const Model& model) {
  if (model.k_h != 0 || model.k_v != 0) throw std::runtime_error("gungho_model port: the vorticity diagnostics are ported at lowest order only");
}

// compute_vorticity_alg with vorticity_in_w1 false: the wind projected onto W1, then the strong curl, in W2
Field vorticity_in_w2(Model& model, const Field& u) {
  FemConstants& c = *model.constants;
  const auto w1 = model.fs(FsKind::W1);
  const Field advected_u(u.fs_ptr(), "advected_u"), u_in_w1(w1, "u_in_w1"), r_u(w1, "r_u"), xi(model.fs(FsKind::W2), "vorticity");
  builtins::setval_X(advected_u, u);
  builtins::setval_c(r_u, 0.0);
  builtins::setval_c(u_in_w1, 0.0);
  psy::invoke(vort_k::w2_to_w1_projection_kernel{}, r_u, advected_u, c.quadrature());
  mass_matrix_solver_alg(c, model.settings.solver, u_in_w1, r_u, false);
  psy::invoke(skeb_kernels::strong_curl_kernel{}, xi, u_in_w1);
  return xi;
}

}  // namespace

std::array<Field, 3> projected_vorticity(Model& model, const Field& u) {
  require_lowest_order(model);
  Field vorticity;
  if (model.settings.vorticity_in_w1) {
    vorticity = Field(model.fs(FsKind::W1), "vorticity");
    compute_vorticity(model, vorticity, u);
  } else {
    vorticity = vorticity_in_w2(model, u);
  }
  // project_output's quadrature of element_order + 3 points is the one the constants have
  const Coordinates& c = model.coordinates;
  const auto w3 = model.fs(FsKind::W3);
  const Field w2_field(model.fs(FsKind::W2), "w2_field");
  std::array<Field, 3> rhs, projected;
  for (int i = 0; i < 3; ++i) {
    rhs[i] = Field(w3, "rhs");
    projected[i] = Field(w3, "projected_field");
    builtins::setval_c(rhs[i], 0.0);
  }
  ops::check_coordinates(c);
  psy::invoke(vort_k::gp_vector_rhs_kernel{c.transform, u.fs().mesh().is_spherical()}, rhs, vorticity, c.chi, c.panel_id, w2_field,
              model.constants->quadrature());
  for (int i = 0; i < 3; ++i) ops::dg_matrix_vector(projected[i], rhs[i], model.constants->inverse_mass_matrix_w3());
  return projected;
}

Field potential_vorticity(Model& model, const Field& u, const Field& theta, const Field& rho) {
  require_lowest_order(model);
  FemConstants& cst = *model.constants;
  const Coordinates& c = model.coordinates;
  const auto w0 = model.fs(FsKind::W0), w3 = model.fs(FsKind::W3);
  const Field xi(model.fs(FsKind::W1), "xi");
  compute_vorticity(model, xi, u);
  // get_rmultiplicity_fv for W0: one over the number of cells that share each vertex
  const Field mult(w0, "multiplicity"), ones(w0, "ones"), rmultiplicity(w0, "rmultiplicity"), theta_in_w0(w0, "theta_in_w0");
  builtins::setval_c(mult, 0.0);
  builtins::setval_c(ones, 1.0);
  psy::invoke(kernels::multiplicity_kernel{}, mult);
  builtins::X_divideby_Y(rmultiplicity, ones, mult);
  builtins::setval_c(theta_in_w0, 0.0);
  psy::invoke(sci_k::sample_field_kernel<>{}, theta_in_w0, rmultiplicity, theta);
  const Field r_pv(w3, "r_pv"), pv(w3, "potential_vorticity");
  ops::check_coordinates(c);
  psy::invoke(vort_k::compute_total_pv_kernel{c.transform, u.fs().mesh().is_spherical()}, r_pv, xi, theta_in_w0, rho, c.chi, c.panel_id,
              model.settings.gw.scaled_omega, model.settings.f_lat, cst.quadrature());
  ops::dg_matrix_vector(pv, r_pv, cst.inverse_mass_matrix_w3());
  return pv;
}

}  // namespace gungho_model
