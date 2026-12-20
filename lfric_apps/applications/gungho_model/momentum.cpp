// The momentum terms of the vector-invariant semi-implicit formulation
// (si_momentum_equation with vector_invariant): ports of
// compute_vorticity_alg (vorticity_in_w1), kinetic_energy_gradient_kernel and
// vorticity_advection_kernel.
#include "applications/gungho_model/momentum.hpp"

#include <Kokkos_Core.hpp>
#include <stdexcept>

#include "applications/gungho_model/momentum_kernels.hpp"
#include "infrastructure/log.hpp"
#include "components/science/builtins.hpp"
#include "components/science/coordinates.hpp"
#include "components/science/fem_kernels.hpp"
#include "components/science/mass_matrix_solver.hpp"
#include "components/science/operators.hpp"

namespace gungho_model {

using namespace lfric;

// Port of compute_vorticity_alg with vorticity_in_w1 and weak_form_u false:
// xi solves M1 xi = C^T u, the weak curl of u in W1.
void compute_vorticity(Model& model, const Field& xi, const Field& u) {
  if (xi.fs().kind() != FsKind::W1) throw std::runtime_error("gungho_model port: only W1 vorticity is ported");
  FemConstants& c = *model.constants;
  const Field advected_u(u.fs_ptr(), "advected_u");
  builtins::setval_X(advected_u, u);
  const Field r_xi(xi.fs_ptr(), "r_xi");
  builtins::setval_c(r_xi, 0.0);
  ops::transpose_matrix_vector(r_xi, advected_u, c.curl());
  ops::enforce_bc(r_xi);
  builtins::setval_c(xi, 0.0);
  mass_matrix_solver_alg(c, model.settings.solver, xi, r_xi);
}

// Port of kinetic_energy_gradient_code (see momentum_kernels.hpp). PSyclone loops to the depth-1 halo, coloured,
// and brings u, chi and panel_id up to date to depth 1; psy::invoke does the same.
void kinetic_energy_gradient(Model& model, const Field& r_u, const Field& u, const kernels::QuadratureViews& q) {
  const Coordinates& c = model.coordinates;
  if (r_u.fs().ndf() > kernels::max_ndf_vector || q.nqp_h * q.nqp_v > kernels::max_nqp)
    throw std::runtime_error("kinetic_energy_gradient: space or quadrature too large");
  ops::check_coordinates(c);
  psy::invoke(mom::kinetic_energy_gradient_kernel{c.transform}, r_u, u, c.chi, c.panel_id, q);
}

// Port of vorticity_advection_code (see momentum_kernels.hpp).
void vorticity_advection(Model& model, const Field& r_u, const Field& u, const Field& xi,
                         const kernels::QuadratureViews& q) {
  const Coordinates& c = model.coordinates;
  if (r_u.fs().ndf() > kernels::max_ndf_vector || q.nqp_h * q.nqp_v > kernels::max_nqp)
    throw std::runtime_error("vorticity_advection: space or quadrature too large");
  ops::check_coordinates(c);
  psy::invoke(mom::vorticity_advection_kernel{c.transform}, r_u, u, xi, c.chi, c.panel_id, q);
}

}  // namespace gungho_model
