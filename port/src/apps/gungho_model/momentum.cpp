// The momentum terms of the vector-invariant semi-implicit formulation
// (si_momentum_equation with vector_invariant): ports of
// compute_vorticity_alg (vorticity_in_w1), kinetic_energy_gradient_kernel and
// vorticity_advection_kernel.
#include "apps/gungho_model/momentum.hpp"

#include <Kokkos_Core.hpp>
#include <stdexcept>

#include "infrastructure/log.hpp"
#include "science/builtins.hpp"
#include "science/coordinates.hpp"
#include "science/fem_kernels.hpp"
#include "science/mass_matrix_solver.hpp"
#include "science/operators.hpp"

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

// Port of kinetic_energy_gradient_code: r_u += integral of K div(v) for each
// W2 test function v, with K = |u|^2 / 2.
void kinetic_energy_gradient(Model& model, const Field& r_u, const Field& u, const kernels::QuadratureViews& q) {
  ops::exchange_if_dirty(u);
  const kernels::Geometry g = ops::make_geometry(model.coordinates);
  const FunctionSpace& w2 = r_u.fs();
  const kernels::Basis w2_basis = w2.basis_at(q.points, false), w2_diff_basis = w2.basis_at(q.points, true);
  const kernels::Basis chi_basis = model.coordinates.chi[0].fs().basis_at(q.points, false);
  const kernels::Basis chi_diff_basis = model.coordinates.chi[0].fs().basis_at(q.points, true);
  if (w2.ndf() > kernels::max_ndf_vector || q.nqp_h * q.nqp_v > kernels::max_nqp)
    throw std::runtime_error("kinetic_energy_gradient: space or quadrature too large");
  const auto ru = r_u.data();
  const kernels::ConstData ud = u.data();
  const kernels::Dofmap map_w2 = w2.dofmap();
  const int nlayers = w2.nlayers(), ndf_w2 = w2.ndf(), nqp_h = q.nqp_h, nqp_v = q.nqp_v;
  const auto wh = q.wqp_h, wv = q.wqp_v;
  const Mesh& mesh = w2.mesh();
  psy::for_each_cell_coloured(
      "kinetic_energy_gradient", mesh, mesh.last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        const int ipanel = static_cast<int>(g.panel_id(g.map_pid(cell, 0)));
        r_def chi1_e[kernels::max_ndf_chi], chi2_e[kernels::max_ndf_chi], chi3_e[kernels::max_ndf_chi];
        for (int k = 0; k < nlayers; ++k) {
          kernels::gather_chi(g, cell, k, chi1_e, chi2_e, chi3_e);
          r_def u_e[kernels::max_ndf_vector], ru_e[kernels::max_ndf_vector];
          for (int df = 0; df < ndf_w2; ++df) {
            u_e[df] = ud(map_w2(cell, df) + k);
            ru_e[df] = 0.0;
          }
          for (int qp2 = 0; qp2 < nqp_v; ++qp2)
            for (int qp1 = 0; qp1 < nqp_h; ++qp1) {
              const int p = qp1 + qp2 * nqp_h;
              r_def jac[3][3], dj;
              coords::quadrature_coordinate_jacobian(g.transform, g.ndf_chi, chi1_e, chi2_e, chi3_e, ipanel,
                                                    chi_basis, chi_diff_basis, p, jac, dj);
              r_def uq[3] = {0.0, 0.0, 0.0};
              for (int df = 0; df < ndf_w2; ++df)
                for (int i = 0; i < 3; ++i) uq[i] = uq[i] + u_e[df] * w2_basis(i, df, p);
              r_def ju[3];
              for (int i = 0; i < 3; ++i) {
                r_def s = 0.0;
                for (int j = 0; j < 3; ++j) s = coords::matmul_step(s, jac[i][j], uq[j]);
                ju[i] = s;
              }
              r_def dot = 0.0;
              for (int i = 0; i < 3; ++i) dot = dot + ju[i] * ju[i];
              const r_def ke = 0.5 * dot / (dj * dj);
              for (int df = 0; df < ndf_w2; ++df) {
                const r_def dv = w2_diff_basis(0, df, p);
                ru_e[df] = ru_e[df] + wh(qp1) * wv(qp2) * dv * ke;
              }
            }
          for (int df = 0; df < ndf_w2; ++df) ru(map_w2(cell, df) + k) = ru(map_w2(cell, df) + k) + ru_e[df];
        }
      });
  r_u.set_dirty();
}

// Port of vorticity_advection_code: r_u -= integral of v . (J^-1 J^-T xi) x u
// for each W2 test function v.
void vorticity_advection(Model& model, const Field& r_u, const Field& u, const Field& xi,
                         const kernels::QuadratureViews& q) {
  ops::exchange_if_dirty(u);
  ops::exchange_if_dirty(xi);
  const kernels::Geometry g = ops::make_geometry(model.coordinates);
  const FunctionSpace &w2 = r_u.fs(), &w1 = xi.fs();
  const kernels::Basis w2_basis = w2.basis_at(q.points, false), w1_basis = w1.basis_at(q.points, false);
  const kernels::Basis chi_basis = model.coordinates.chi[0].fs().basis_at(q.points, false);
  const kernels::Basis chi_diff_basis = model.coordinates.chi[0].fs().basis_at(q.points, true);
  if (w2.ndf() > kernels::max_ndf_vector || q.nqp_h * q.nqp_v > kernels::max_nqp)
    throw std::runtime_error("vorticity_advection: space or quadrature too large");
  const auto ru = r_u.data();
  const kernels::ConstData ud = u.data(), xd = xi.data();
  const kernels::Dofmap map_w2 = w2.dofmap(), map_w1 = w1.dofmap();
  const int nlayers = w2.nlayers(), ndf_w2 = w2.ndf(), ndf_w1 = w1.ndf(), nqp_h = q.nqp_h, nqp_v = q.nqp_v;
  const auto wh = q.wqp_h, wv = q.wqp_v;
  const Mesh& mesh = w2.mesh();
  psy::for_each_cell_coloured(
      "vorticity_advection", mesh, mesh.last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        const int ipanel = static_cast<int>(g.panel_id(g.map_pid(cell, 0)));
        r_def chi1_e[kernels::max_ndf_chi], chi2_e[kernels::max_ndf_chi], chi3_e[kernels::max_ndf_chi];
        for (int k = 0; k < nlayers; ++k) {
          kernels::gather_chi(g, cell, k, chi1_e, chi2_e, chi3_e);
          for (int qp2 = 0; qp2 < nqp_v; ++qp2)
            for (int qp1 = 0; qp1 < nqp_h; ++qp1) {
              const int p = qp1 + qp2 * nqp_h;
              r_def vq[3] = {0.0, 0.0, 0.0};
              for (int df = 0; df < ndf_w1; ++df)
                for (int i = 0; i < 3; ++i) vq[i] = vq[i] + xd(map_w1(cell, df) + k) * w1_basis(i, df, p);
              r_def jac[3][3], dj;
              coords::pointwise_coordinate_jacobian(g.transform, g.ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, chi_basis,
                                                    chi_diff_basis, p, jac, dj);
              // pointwise_coordinate_jacobian_inverse
              const r_def idj = 1.0 / dj;
              r_def ji[3][3];
              ji[0][0] = (jac[1][1] * jac[2][2] - jac[1][2] * jac[2][1]) * idj;
              ji[0][1] = -(jac[0][1] * jac[2][2] - jac[0][2] * jac[2][1]) * idj;
              ji[0][2] = (jac[0][1] * jac[1][2] - jac[0][2] * jac[1][1]) * idj;
              ji[1][0] = -(jac[1][0] * jac[2][2] - jac[1][2] * jac[2][0]) * idj;
              ji[1][1] = (jac[0][0] * jac[2][2] - jac[0][2] * jac[2][0]) * idj;
              ji[1][2] = -(jac[0][0] * jac[1][2] - jac[0][2] * jac[1][0]) * idj;
              ji[2][0] = (jac[1][0] * jac[2][1] - jac[1][1] * jac[2][0]) * idj;
              ji[2][1] = -(jac[0][0] * jac[2][1] - jac[0][1] * jac[2][0]) * idj;
              ji[2][2] = (jac[0][0] * jac[1][1] - jac[0][1] * jac[1][0]) * idj;
              // jac = MATMUL(jac_inv, TRANSPOSE(jac_inv))
              r_def m[3][3];
              for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j) {
                  r_def s = 0.0;
                  for (int l = 0; l < 3; ++l) s = coords::matmul_step(s, ji[i][l], ji[j][l]);
                  m[i][j] = s;
                }
              const r_def w = wh(qp1) * wv(qp2);
              r_def jv[3];
              for (int i = 0; i < 3; ++i) {
                r_def s = 0.0;
                for (int j = 0; j < 3; ++j) s = coords::matmul_step(s, m[i][j], vq[j]);
                jv[i] = w * s;
              }
              r_def uq[3] = {0.0, 0.0, 0.0};
              for (int df = 0; df < ndf_w2; ++df)
                for (int i = 0; i < 3; ++i) uq[i] = uq[i] + ud(map_w2(cell, df) + k) * w2_basis(i, df, p);
              const r_def term[3] = {jv[1] * uq[2] - jv[2] * uq[1], jv[2] * uq[0] - jv[0] * uq[2],
                                     jv[0] * uq[1] - jv[1] * uq[0]};
              for (int df = 0; df < ndf_w2; ++df) {
                r_def dot = 0.0;
                for (int i = 0; i < 3; ++i) dot = dot + w2_basis(i, df, p) * term[i];
                ru(map_w2(cell, df) + k) = ru(map_w2(cell, df) + k) - dot;
              }
            }
        }
      });
  r_u.set_dirty();
}

}  // namespace gungho_model
