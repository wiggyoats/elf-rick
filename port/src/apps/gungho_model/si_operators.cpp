#include <cstring>
// The operators of the semi-implicit time step, linearised about a reference
// state: ports of gungho's si_operators_alg_mod (for one mesh level, lowest
// order, variables eliminated "discretely") and the kernels it calls, plus
// the constants it takes from solver_constants_mod and dycore_constants_mod.
//
// The solver works in LFRic's r_solver precision (32 bits by default), so
// most of this file is 32-bit arithmetic written in the order the Fortran
// evaluates it.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>

#include "apps/gungho_model/semi_implicit.hpp"
#include "apps/gungho_model/lam.hpp"
#include "infrastructure/log.hpp"
#include "infrastructure/psy.hpp"
#include "infrastructure/quadrature.hpp"
#include "science/builtins.hpp"
#include "science/coordinates.hpp"
#include "science/dynamics.hpp"
#include "science/kernels.hpp"
#include "science/operators.hpp"

namespace gungho_model {

using namespace lfric;

namespace {

using S = r_solver;
using SBasis = Kokkos::View<const S***>;  // (component, df, evaluation point)

// A function space's basis in solver precision: the kernels' "real(basis, r_solver)".
SBasis solver_basis(const FunctionSpace& fs, const std::vector<std::array<r_def, 3>>& points, const bool derivative) {
  const auto b = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), fs.basis_at(points, derivative));
  Kokkos::View<S***> out("solver_basis", b.extent(0), b.extent(1), b.extent(2));
  const auto host = Kokkos::create_mirror_view(out);
  for (std::size_t d = 0; d < b.extent(0); ++d)
    for (std::size_t df = 0; df < b.extent(1); ++df)
      for (std::size_t p = 0; p < b.extent(2); ++p) host(d, df, p) = static_cast<S>(b(d, df, p));
  Kokkos::deep_copy(out, host);
  return out;
}

std::vector<std::array<r_def, 3>> nodal_points(const FunctionSpace& fs) {
  std::vector<std::array<r_def, 3>> nodes;
  for (int df = 0; df < fs.ndf(); ++df) nodes.push_back(fs.nodal_coords(df));
  return nodes;
}

// Quadrature weights as the kernels use them: the 64-bit product of the
// horizontal and vertical weights, then converted. (point = qp1 + qp2 nqp_h)
Kokkos::View<const S*> solver_weights(const kernels::QuadratureViews& q) {
  Kokkos::View<S*> out("wqp", q.nqp_h * q.nqp_v);
  const auto host = Kokkos::create_mirror_view(out);
  for (int qp2 = 0; qp2 < q.nqp_v; ++qp2)
    for (int qp1 = 0; qp1 < q.nqp_h; ++qp1)
      host(qp1 + qp2 * q.nqp_h) = static_cast<S>(q.wqp_h_host[qp1] * q.wqp_v_host[qp2]);
  Kokkos::deep_copy(out, host);
  return out;
}

// x = x ** (-1), as the Fortran's integer power does it.
template <class Real>
void inc_X_powint_minus_one(const FieldT<Real>& x) {
  const auto xd = x.data();
  psy::for_each_dof("inc_X_powint_n", x.fs().last_dof_annexed(), KOKKOS_LAMBDA(const int df) { xd(df) = Real(1) / xd(df); });
  x.set_dirty();
}

// x = a x y
template <class Real>
void inc_aX_times_Y(const Real a, const FieldT<Real>& x, const FieldT<Real>& y) {
  const auto xd = x.data();
  const Kokkos::View<const Real*> yd = y.data();
  psy::for_each_dof(
      "inc_aX_times_Y", x.fs().last_dof_annexed(), KOKKOS_LAMBDA(const int df) { xd(df) = a * xd(df) * yd(df); });
  x.set_dirty();
}

// Port of multiplicity_kernel: how many cells share each dof.
Field nodal_multiplicity(const std::shared_ptr<const FunctionSpace>& fs) {
  const Field multiplicity(fs, "nodal_multiplicity");
  builtins::setval_c(multiplicity, 0.0);
  const auto m = multiplicity.data();
  const kernels::Dofmap map = fs->dofmap();
  const int nlayers = fs->nlayers(), ndf = fs->ndf();
  const Mesh& mesh = fs->mesh();
  psy::for_each_cell_coloured(
      "multiplicity", mesh, mesh.last_halo_cell(1),
      KOKKOS_LAMBDA(const int cell) { kernels::multiplicity_code(cell, nlayers, m, ndf, map); });
  multiplicity.set_dirty();
  return multiplicity;
}

// Port of get_normalisation for W2 (w2_normalisation_kernel): one over the
// physical length of each W2 basis function at its own node.
Field compute_w2_normalisation(const LevelRef& L) {
  const auto w2 = L.fs(FsKind::W2);
  const Coordinates& c = *L.coordinates;
  const auto g = ops::make_geometry(c);
  const Field multiplicity = nodal_multiplicity(w2);
  ops::exchange_if_dirty(multiplicity);
  const Field normalisation(w2, "w2_normalisation");
  builtins::setval_c(normalisation, 0.0);

  const auto nodes = nodal_points(*w2);
  const kernels::Basis basis = w2->basis_at(nodes, false);
  const kernels::Basis chi_basis = c.chi[0].fs().basis_at(nodes, false);
  const kernels::Basis chi_diff_basis = c.chi[0].fs().basis_at(nodes, true);
  const auto norm = normalisation.data();
  const kernels::ConstData mult = multiplicity.data();
  const kernels::Dofmap map = w2->dofmap();
  const int nlayers = w2->nlayers(), ndf = w2->ndf();
  const Mesh& mesh = w2->mesh();
  psy::for_each_cell_coloured(
      "w2_normalisation", mesh, mesh.last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        const int ipanel = static_cast<int>(g.panel_id(g.map_pid(cell, 0)));
        r_def chi1_e[kernels::max_ndf_chi], chi2_e[kernels::max_ndf_chi], chi3_e[kernels::max_ndf_chi];
        for (int k = 0; k < nlayers; ++k) {
          kernels::gather_chi(g, cell, k, chi1_e, chi2_e, chi3_e);
          for (int df = 0; df < ndf; ++df) {
            r_def jac[3][3], dj;
            coords::pointwise_coordinate_jacobian(g.transform, g.ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, chi_basis,
                                                  chi_diff_basis, df, jac, dj);
            // JTJ = MATMUL(TRANSPOSE(J), J) and Jv = MATMUL(JTJ, v): both are
            // summed in order with fused multiply-adds (measured).
            r_def jtj[3][3], jv[3];
            for (int a = 0; a < 3; ++a)
              for (int b = 0; b < 3; ++b) {
                r_def s = 0.0;
                for (int l = 0; l < 3; ++l) s = coords::matmul_step(s, jac[l][a], jac[l][b]);
                jtj[a][b] = s;
              }
            for (int a = 0; a < 3; ++a) {
              r_def s = 0.0;
              for (int b = 0; b < 3; ++b) s = coords::matmul_step(s, jtj[a][b], basis(b, df, df));
              jv[a] = s;
            }
            r_def dot = 0.0;
            for (int a = 0; a < 3; ++a) dot = dot + jv[a] * basis(a, df, df);
            const int i = map(cell, df) + k;
            norm(i) = norm(i) + Kokkos::sqrt(dot) / mult(i);
          }
        }
      });
  normalisation.set_dirty();
  inc_X_powint_minus_one(normalisation);
  return normalisation;
}

// Port of sort_ref_kernel: makes the reference potential temperature of each
// column increase with height (an insertion sort).
void sort_ref(const SolverField& theta) {
  const auto t = theta.data();
  const kernels::Dofmap map = theta.fs().dofmap();
  const int nlayers = theta.fs().nlayers();
  psy::for_each_cell(
      "sort_ref", theta.fs().mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        const int base = map(cell, 0);
        for (int k = 1; k <= nlayers; ++k) {
          const S theta_k = t(base + k);
          int kcnt = k;
          while (t(base + kcnt - 1) > theta_k) {
            t(base + kcnt) = t(base + kcnt - 1);
            kcnt = kcnt - 1;
            if (kcnt == 0) break;
          }
          t(base + kcnt) = theta_k;
        }
      });
  theta.set_dirty();
}

// Port of sample_eos_operators_code: the equation of state linearised about
// the reference state, sampled at the W3 nodes.
void sample_eos_operators(const SolverOperator& m3_exner_star, const SolverOperator& m3_rho_star,
                          const SolverOperator& p3theta, const SolverField& exner, const SolverField& rho,
                          const SolverField& theta, const r_def kappa, const r_def rd, const r_def p_zero) {
  for (const SolverField* f : {&exner, &rho, &theta}) ops::exchange_if_dirty(*f);
  const FunctionSpace &w3 = exner.fs(), &wt = theta.fs();
  const auto nodes = nodal_points(w3);
  const SBasis basis_w3 = solver_basis(w3, nodes, false), basis_wt = solver_basis(wt, nodes, false);
  const auto m3exner = m3_exner_star.matrix(), m3rho = m3_rho_star.matrix(), p3t = p3theta.matrix();
  const Kokkos::View<const S*> ex = exner.data(), rh = rho.data(), th = theta.data();
  const kernels::Dofmap map_w3 = w3.dofmap(), map_wt = wt.dofmap();
  const int nlayers = w3.nlayers(), ndf_w3 = w3.ndf(), ndf_wt = wt.ndf();
  const S p0_over_rd = static_cast<S>(p_zero / rd);
  const S onemk_over_k = static_cast<S>((1.0 - kappa) / kappa);
  psy::for_each_cell(
      "sample_eos_operators", w3.mesh().last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        for (int k = 0; k < nlayers; ++k) {
          const int ik = cell * nlayers + k;
          for (int df = 0; df < ndf_w3; ++df) {
            for (int df3 = 0; df3 < ndf_w3; ++df3) {
              m3exner(ik, df, df3) = 0;
              m3rho(ik, df, df3) = 0;
            }
            for (int dft = 0; dft < ndf_wt; ++dft) p3t(ik, df, dft) = 0;
          }
          for (int df = 0; df < ndf_w3; ++df) {
            S exner_cell = 0, rho_cell = 0, theta_cell = 0;
            for (int df3 = 0; df3 < ndf_w3; ++df3) {
              exner_cell = exner_cell + ex(map_w3(cell, df3) + k) * basis_w3(0, df3, df);
              rho_cell = rho_cell + rh(map_w3(cell, df3) + k) * basis_w3(0, df3, df);
            }
            for (int dft = 0; dft < ndf_wt; ++dft)
              theta_cell = theta_cell + th(map_wt(cell, dft) + k) * basis_wt(0, dft, df);
            for (int df3 = 0; df3 < ndf_w3; ++df3) {
              m3exner(ik, df, df3) =
                  m3exner(ik, df, df3) + onemk_over_k *
                                             (p0_over_rd * Kokkos::pow(exner_cell, onemk_over_k) / (rho_cell * theta_cell)) *
                                             basis_w3(0, df3, df) / exner_cell;
              m3rho(ik, df, df3) = m3rho(ik, df, df3) + basis_w3(0, df3, df) / rho_cell;
            }
            for (int dft = 0; dft < ndf_wt; ++dft)
              p3t(ik, df, dft) = p3t(ik, df, dft) + basis_wt(0, dft, df) / theta_cell;
          }
        }
      });
}

// Port of project_eos_operators_code (lowest order): the linearised equation
// of state projected onto W3 with quadrature, in solver precision, times
// the inverse W3 mass matrix.
void project_eos_operators(const LevelRef& L, const SolverOperator& m3_exner_star, const SolverOperator& m3_rho_star,
                           const SolverOperator& p3theta, const SolverOperator& m3_inv, const SolverField& exner,
                           const SolverField& rho, const SolverField& theta, const r_def kappa, const r_def rd,
                           const r_def p_zero, const kernels::QuadratureViews& q) {
  for (const SolverField* f : {&exner, &rho, &theta}) ops::exchange_if_dirty(*f);
  const Coordinates& c = *L.coordinates;
  const bool planar = !exner.fs().mesh().is_spherical();
  if ((c.transform.xyz && !planar) || c.transform.to_stretch)
    throw std::runtime_error("gungho_model port: the projected equation of state is ported for native coordinates only");
  const auto g = ops::make_geometry(c);
  const FunctionSpace &w3 = exner.fs(), &wt = theta.fs();
  const SBasis basis_w3 = solver_basis(w3, q.points, false), basis_wt = solver_basis(wt, q.points, false);
  const SBasis basis_chi = solver_basis(c.chi[0].fs(), q.points, false);
  const SBasis diff_basis_chi = solver_basis(c.chi[0].fs(), q.points, true);
  const auto m3exner = m3_exner_star.matrix(), m3rho = m3_rho_star.matrix(), p3t = p3theta.matrix();
  const Kokkos::View<const S***> minv = m3_inv.matrix();
  const Kokkos::View<const S*> ex = exner.data(), rh = rho.data(), th = theta.data();
  const kernels::Dofmap map_w3 = w3.dofmap(), map_wt = wt.dofmap();
  const int nlayers = w3.nlayers(), ndf_w3 = w3.ndf(), ndf_wt = wt.ndf(), nqp_h = q.nqp_h, nqp_v = q.nqp_v;
  if (ndf_w3 > kernels::max_ndf_local || ndf_wt > kernels::max_ndf_local)
    throw std::runtime_error("project_eos_operators: element order too high");
  const auto wh = q.wqp_h, wv = q.wqp_v;
  const S p0_over_rd = static_cast<S>(p_zero / rd);
  const S onemk_over_k = static_cast<S>((1.0 - kappa) / kappa);
  const S radius = static_cast<S>(c.transform.scaled_radius);
  psy::for_each_cell(
      "project_eos_operators", w3.mesh().last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        const int ipanel = static_cast<int>(g.panel_id(g.map_pid(cell, 0)));
        for (int k = 0; k < nlayers; ++k) {
          S chi1[kernels::max_ndf_chi], chi2[kernels::max_ndf_chi], chi3[kernels::max_ndf_chi];
          for (int df = 0; df < g.ndf_chi; ++df) {
            const int i = g.map_chi(cell, df) + k;
            chi1[df] = static_cast<S>(g.chi1(i));
            chi2[df] = static_cast<S>(g.chi2(i));
            chi3[df] = static_cast<S>(g.chi3(i));
          }
          const int ik = cell * nlayers + k;
          constexpr int M = kernels::max_ndf_local;
          S m_ex[M][M], m_rh[M][M], p_th[M][M];
          for (int a = 0; a < ndf_w3; ++a) {
            for (int b = 0; b < ndf_w3; ++b) m_ex[a][b] = m_rh[a][b] = 0;
            for (int b = 0; b < ndf_wt; ++b) p_th[a][b] = 0;
          }
          for (int qp2 = 0; qp2 < nqp_v; ++qp2)
            for (int qp1 = 0; qp1 < nqp_h; ++qp1) {
              const int p = qp1 + qp2 * nqp_h;
              S jac[3][3], dj;
              coords::pointwise_coordinate_jacobian_r32(radius, g.ndf_chi, chi1, chi2, chi3, ipanel, basis_chi,
                                                        diff_basis_chi, p, jac, dj, planar);
              S exner_quad = 0, rho_quad = 0;
              for (int df = 0; df < ndf_w3; ++df) {
                exner_quad = exner_quad + ex(map_w3(cell, df) + k) * basis_w3(0, df, p);
                rho_quad = rho_quad + rh(map_w3(cell, df) + k) * basis_w3(0, df, p);
              }
              S theta_quad = 0;
              for (int dft = 0; dft < ndf_wt; ++dft) theta_quad = theta_quad + th(map_wt(cell, dft) + k) * basis_wt(0, dft, p);
              const S wt_q = static_cast<S>(wh(qp1) * wv(qp2)) * dj;
              const S integrand1 =
                  wt_q * onemk_over_k * (p0_over_rd * Kokkos::pow(exner_quad, onemk_over_k) / (rho_quad * theta_quad)) /
                  exner_quad;
              const S integrand2 = wt_q / rho_quad;
              const S integrand3 = wt_q / theta_quad;
              for (int df2 = 0; df2 < ndf_w3; ++df2)
                for (int df1 = 0; df1 < ndf_w3; ++df1) {
                  m_ex[df1][df2] = m_ex[df1][df2] + integrand1 * basis_w3(0, df1, p) * basis_w3(0, df2, p);
                  m_rh[df1][df2] = m_rh[df1][df2] + integrand2 * basis_w3(0, df1, p) * basis_w3(0, df2, p);
                }
              for (int df2 = 0; df2 < ndf_wt; ++df2)
                for (int df1 = 0; df1 < ndf_w3; ++df1)
                  p_th[df1][df2] = p_th[df1][df2] + integrand3 * basis_w3(0, df1, p) * basis_wt(0, df2, p);
            }
          // MATMUL(m3_inv(ik,:,:), .) on array sections: the library's
          // column-update loop, each element's terms in order with fused
          // multiply-adds.
          const auto mm = [&](const S (*b)[M], const int ncol, const auto& out) {
            for (int a = 0; a < ndf_w3; ++a)
              for (int c = 0; c < ncol; ++c) {
                S sum = 0;
                for (int l = 0; l < ndf_w3; ++l) sum = coords::matmul_step(sum, minv(ik, a, l), b[l][c]);
                out(a, c) = sum;
              }
          };
          mm(p_th, ndf_wt, [&](int a, int c) -> S& { return p3t(ik, a, c); });
          mm(m_ex, ndf_w3, [&](int a, int c) -> S& { return m3exner(ik, a, c); });
          mm(m_rh, ndf_w3, [&](int a, int c) -> S& { return m3rho(ik, a, c); });
        }
      });
}

// Port of sample_flux_code with a wind of one: the reference density at
// each W2 node, the mean of the cells that share it.
// Port of mg_flux_code (used whenever l_multigrid is set): the reference
// density at each W2 node as half of each neighbouring cell's value, added.
void mg_flux(const SolverField& rho_at_u, const SolverField& rho) {
  builtins::setval_c(rho_at_u, 0.0);
  ops::exchange_if_dirty(rho);
  const FunctionSpace &w2 = rho_at_u.fs(), &w3 = rho.fs();
  const SBasis basis_q = solver_basis(w3, nodal_points(w2), false);
  const auto flux = rho_at_u.data();
  const Kokkos::View<const S*> q = rho.data();
  const kernels::Dofmap map_f = w2.dofmap(), map_q = w3.dofmap();
  const int nlayers = w2.nlayers(), ndf_f = w2.ndf(), ndf_q = w3.ndf();
  const Mesh& mesh = w2.mesh();
  psy::for_each_cell_coloured(
      "mg_flux", mesh, mesh.last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        for (int k = 0; k < nlayers; ++k)
          for (int df = 0; df < ndf_f; ++df) {
            S q_at_node = 0;
            for (int df_q = 0; df_q < ndf_q; ++df_q) q_at_node = q_at_node + q(map_q(cell, df_q) + k) * basis_q(0, df_q, df);
            const int loc = map_f(cell, df) + k;
            flux(loc) = flux(loc) + S(0.5) * q_at_node;
          }
      });
  rho_at_u.set_dirty();
}

void sample_density_at_w2(const LevelRef& L, const SolverField& rho_at_u, const SolverField& rho) {
  const auto w2 = L.fs(FsKind::W2);
  // get_rmultiplicity_fv: one over the multiplicity, in 64 bits, then converted.
  const Field multiplicity = nodal_multiplicity(w2), ones_rdef(w2), rmultiplicity_rdef(w2);
  builtins::setval_c(ones_rdef, 1.0);
  builtins::X_divideby_Y(rmultiplicity_rdef, ones_rdef, multiplicity);
  const SolverField rmultiplicity(w2), ones(w2);
  builtins::real_to_real_X(rmultiplicity, rmultiplicity_rdef);
  builtins::setval_c(ones, 1.0);
  builtins::setval_c(rho_at_u, 0.0);
  ops::exchange_if_dirty(rmultiplicity);
  ops::exchange_if_dirty(rho);

  const FunctionSpace& w3 = rho.fs();
  const SBasis basis_q = solver_basis(w3, nodal_points(*w2), false);
  const auto flux = rho_at_u.data();
  const Kokkos::View<const S*> u = ones.data(), rm = rmultiplicity.data(), q = rho.data();
  const kernels::Dofmap map_f = w2->dofmap(), map_q = w3.dofmap();
  const int nlayers = w2->nlayers(), ndf_f = w2->ndf(), ndf_q = w3.ndf();
  const Mesh& mesh = w2->mesh();
  psy::for_each_cell_coloured(
      "sample_flux", mesh, mesh.last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        for (int k = 0; k < nlayers; ++k)
          for (int df = 0; df < ndf_f; ++df) {
            S q_at_node = 0;
            for (int df_q = 0; df_q < ndf_q; ++df_q) q_at_node = q_at_node + q(map_q(cell, df_q) + k) * basis_q(0, df_q, df);
            const int loc = map_f(cell, df) + k;
            flux(loc) = flux(loc) + u(loc) * q_at_node * rm(loc);
          }
      });
  rho_at_u.set_dirty();
}

// Dofs of a lowest-order W2 cell: the faces W, S, E, N, bottom, top.
enum { W2_W = 0, W2_S = 1, W2_E = 2, W2_N = 3, W2_B = 4, W2_T = 5 };

// The basis functions of the three spaces at the points of a quadrature rule.
// The vertical W2 dofs at any order (the weighted_proj_*v kernels'
// selection): the w volume dofs and the bottom and top face dofs.
struct VerticalW2 {
  int h_vol = 0, vol = 0, w2h_plus_v_vol = 0;
  explicit VerticalW2(const FunctionSpace& w2) {
    const int k_h = w2.element_order_h(), k_v = w2.element_order_v();
    const int w2h = 2 * (k_h + 1) * (k_h + 2) * (k_v + 1);
    h_vol = 2 * k_h * (k_h + 1) * (k_v + 1);
    const int v_vol = (k_h + 1) * (k_h + 1) * k_v;
    vol = h_vol + v_vol;
    w2h_plus_v_vol = w2h + v_vol;
  }
  // df is zero-based.
  KOKKOS_INLINE_FUNCTION bool operator()(const int df) const {
    return df >= h_vol && (df < vol || df >= w2h_plus_v_vol);
  }
};

struct QuadratureBasis {
  SBasis w2, diff_w2, w3, wt, diff_wt;
  Kokkos::View<const S*> weights;
  int nqp = 0;
};
QuadratureBasis quadrature_basis(const LevelRef& L, const kernels::QuadratureViews& q) {
  const auto w2 = L.fs(FsKind::W2), w3 = L.fs(FsKind::W3), wt = L.fs(FsKind::Wtheta);
  return {solver_basis(*w2, q.points, false), solver_basis(*w2, q.points, true), solver_basis(*w3, q.points, false),
          solver_basis(*wt, q.points, false), solver_basis(*wt, q.points, true), solver_weights(q), q.nqp_h * q.nqp_v};
}

// Ports of weighted_proj_2thetav_code and weighted_proj_theta2v_code, for
// lowest-order elements: only the two vertical W2 dofs take part.
//   p2theta: Wtheta -> W2, the pressure gradient's dependence on theta
//   ptheta2: W2 -> Wtheta, the advection of the reference theta by the wind
void weighted_projections(const SolverOperator& p2theta, const SolverOperator& ptheta2, const SolverField& exner,
                          const SolverField& theta, const SolverField& moist_dyn_factor, const QuadratureBasis& b) {
  for (const SolverField* f : {&exner, &theta, &moist_dyn_factor}) ops::exchange_if_dirty(*f);
  const FunctionSpace &w3 = exner.fs(), &wt = theta.fs(), &w2 = p2theta.fs_to();
  const auto p2t = p2theta.matrix(), pt2 = ptheta2.matrix();
  const Kokkos::View<const S*> ex = exner.data(), th = theta.data(), moist = moist_dyn_factor.data();
  const kernels::Dofmap map_w3 = w3.dofmap(), map_wt = wt.dofmap();
  const int nlayers = w3.nlayers(), ndf_w2 = w2.ndf(), ndf_w3 = w3.ndf(), ndf_wt = wt.ndf(), nqp = b.nqp;
  const VerticalW2 vert(w2);
  psy::for_each_cell(
      "weighted_proj_2thetav", w3.mesh().last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        for (int k = 0; k < nlayers; ++k) {
          const int ik = cell * nlayers + k;
          for (int df2 = 0; df2 < ndf_w2; ++df2)
            for (int df0 = 0; df0 < ndf_wt; ++df0) {
              p2t(ik, df2, df0) = 0;
              pt2(ik, df0, df2) = 0;
            }
          for (int p = 0; p < nqp; ++p) {
            S exner_quad = 0;
            for (int df = 0; df < ndf_w3; ++df) exner_quad = exner_quad + ex(map_w3(cell, df) + k) * b.w3(0, df, p);
            const S integrand = exner_quad * b.weights(p);
            for (int df0 = 0; df0 < ndf_wt; ++df0)
              for (int df2 = vert.h_vol; df2 < ndf_w2; ++df2) if (vert(df2)) {
                S dot = 0;
                for (int d = 0; d < 3; ++d) dot = dot + b.w2(d, df2, p) * b.diff_wt(d, df0, p);
                const S div_gamma_v = b.diff_w2(0, df2, p) * b.wt(0, df0, p) + dot;
                p2t(ik, df2, df0) = p2t(ik, df2, df0) + integrand * div_gamma_v * moist(map_wt(cell, df0) + k);
              }
          }
          for (int p = 0; p < nqp; ++p) {
            S theta_at_quad = 0;
            for (int df = 0; df < ndf_wt; ++df) theta_at_quad = theta_at_quad + th(map_wt(cell, df) + k) * b.wt(0, df, p);
            const S i1 = theta_at_quad * b.weights(p);
            for (int df2 = vert.h_vol; df2 < ndf_w2; ++df2) if (vert(df2))
              for (int dft = 0; dft < ndf_wt; ++dft) {
                S dot = 0;
                for (int d = 0; d < 3; ++d) dot = dot + b.diff_wt(d, dft, p) * b.w2(d, df2, p);
                const S div_gamma_v = b.wt(0, dft, p) * b.diff_w2(0, df2, p) + dot;
                pt2(ik, dft, df2) = pt2(ik, dft, df2) - div_gamma_v * i1;
              }
          }
        }
      });
}

// Ports of weighted_proj_2theta_code, weighted_proj_theta2_code and their
// boundary parts (weighted_proj_theta2_bd_code, weighted_proj_2theta_bd_code):
// the same two operators as weighted_projections, with every W2 dof, for
// p2theta_vert = false. On the side faces exner and theta are the mean of the
// two cells there; cells without all four neighbours skip that part.
void weighted_projections_full(const SolverOperator& p2theta, const SolverOperator& ptheta2, const SolverField& exner,
                               const SolverField& theta, const SolverField& moist_dyn_factor, const QuadratureBasis& b,
                               const QuadratureFace& qf) {
  // invoke_14: exner and theta are read with a depth-1 stencil from halo cells.
  if (exner.is_dirty(2)) exner.halo_exchange(2);
  ops::exchange_if_dirty(moist_dyn_factor);
  if (theta.is_dirty(2)) theta.halo_exchange(2);
  const FunctionSpace &w3 = exner.fs(), &wt = theta.fs(), &w2 = p2theta.fs_to();
  const Mesh& mesh = w3.mesh();
  const auto p2t = p2theta.matrix(), pt2 = ptheta2.matrix();
  const Kokkos::View<const S*> ex = exner.data(), th = theta.data(), moist = moist_dyn_factor.data();
  const kernels::Dofmap map_w3 = w3.dofmap(), map_wt = wt.dofmap();
  const int nlayers = w3.nlayers(), ndf_w2 = w2.ndf(), ndf_w3 = w3.ndf(), ndf_wt = wt.ndf(), nqp = b.nqp;
  const int ncells = mesh.last_halo_cell(1);

  // Face quadrature, converted to solver precision as the kernels do.
  const int nqp_f = qf.np;
  const auto to_solver = [&](const FunctionSpace& fs) {
    const kernels::FaceBasis f = ops::face_basis(fs, qf);
    const auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), f);
    Kokkos::View<S****> out("face_basis_r_solver", h.extent(0), h.extent(1), h.extent(2), h.extent(3));
    const auto oh = Kokkos::create_mirror_view(out);
    for (std::size_t a = 0; a < h.extent(0); ++a)
      for (std::size_t c = 0; c < h.extent(1); ++c)
        for (std::size_t d = 0; d < h.extent(2); ++d)
          for (std::size_t e = 0; e < h.extent(3); ++e) oh(a, c, d, e) = static_cast<S>(h(a, c, d, e));
    Kokkos::deep_copy(out, oh);
    return Kokkos::View<const S****>(out);
  };
  const auto w2_face = to_solver(w2), w3_face = to_solver(w3), wt_face = to_solver(wt);
  Kokkos::View<S**> weights_view("wqp_f", nqp_f, 4);
  {
    const auto wh = Kokkos::create_mirror_view(weights_view);
    for (int face = 0; face < 4; ++face)
      for (int qp = 0; qp < nqp_f; ++qp) wh(qp, face) = static_cast<S>(qf.weights[face][qp]);
    Kokkos::deep_copy(weights_view, wh);
  }
  const Kokkos::View<const S**> wqp_f = weights_view;
  // Outward normals of the side faces W, S, E, N.
  Kokkos::View<S**> normal_view("outward_normals", 3, 4);
  {
    const r_def normal[4][3] = {{-1.0, 0.0, 0.0}, {0.0, -1.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}};
    const auto nh = Kokkos::create_mirror_view(normal_view);
    for (int face = 0; face < 4; ++face)
      for (int d = 0; d < 3; ++d) nh(d, face) = static_cast<S>(normal[face][d]);
    Kokkos::deep_copy(normal_view, nh);
  }
  const Kokkos::View<const S**> normals = normal_view;
  const StencilDofmap& st_w3 = w3.stencil_cross(1);
  const StencilDofmap& st_wt = wt.stencil_cross(1);
  const Kokkos::View<const int***> stencil_w3 = st_w3.dofmap, stencil_wt = st_wt.dofmap;
  const Kokkos::View<const int*> size_w3 = st_w3.local_size, size_wt = st_wt.local_size;
  const auto adjacent = ops::adjacent_face(mesh);

  psy::for_each_cell(
      "weighted_proj_2theta", ncells, KOKKOS_LAMBDA(const int cell) {
        for (int k = 0; k < nlayers; ++k) {
          const int ik = cell * nlayers + k;
          for (int df2 = 0; df2 < ndf_w2; ++df2)
            for (int df0 = 0; df0 < ndf_wt; ++df0) p2t(ik, df2, df0) = 0;
          for (int p = 0; p < nqp; ++p) {
            S exner_quad = 0;
            for (int df = 0; df < ndf_w3; ++df) exner_quad = exner_quad + ex(map_w3(cell, df) + k) * b.w3(0, df, p);
            const S integrand = exner_quad * b.weights(p);
            for (int df0 = 0; df0 < ndf_wt; ++df0)
              for (int df2 = 0; df2 < ndf_w2; ++df2) {
                S dot = 0;
                for (int d = 0; d < 3; ++d) dot = dot + b.w2(d, df2, p) * b.diff_wt(d, df0, p);
                const S div_gamma_v = b.diff_w2(0, df2, p) * b.wt(0, df0, p) + dot;
                p2t(ik, df2, df0) = p2t(ik, df2, df0) + integrand * div_gamma_v * moist(map_wt(cell, df0) + k);
              }
          }
        }
      });
  psy::for_each_cell(
      "weighted_proj_theta2", ncells, KOKKOS_LAMBDA(const int cell) {
        for (int k = 0; k < nlayers; ++k) {
          const int ik = cell * nlayers + k;
          for (int dft = 0; dft < ndf_wt; ++dft)
            for (int df2 = 0; df2 < ndf_w2; ++df2) pt2(ik, dft, df2) = 0;
          for (int p = 0; p < nqp; ++p) {
            S theta_at_quad = 0;
            for (int df = 0; df < ndf_wt; ++df) theta_at_quad = theta_at_quad + th(map_wt(cell, df) + k) * b.wt(0, df, p);
            const S i1 = theta_at_quad * b.weights(p);
            for (int df2 = 0; df2 < ndf_w2; ++df2)
              for (int dft = 0; dft < ndf_wt; ++dft) {
                S dot = 0;
                for (int d = 0; d < 3; ++d) dot = dot + b.diff_wt(d, dft, p) * b.w2(d, df2, p);
                const S div_gamma_v = b.wt(0, dft, p) * b.diff_w2(0, df2, p) + dot;
                pt2(ik, dft, df2) = pt2(ik, dft, df2) - div_gamma_v * i1;
              }
          }
        }
      });
  psy::for_each_cell(
      "weighted_proj_theta2_bd", ncells, KOKKOS_LAMBDA(const int cell) {
        if (size_wt(cell) < 5) return;
        for (int k = 0; k < nlayers; ++k) {
          const int ik = cell * nlayers + k;
          for (int face = 0; face < 4; ++face) {
            const int face_next = adjacent(cell, face);
            for (int qp = 0; qp < nqp_f; ++qp) {
              S theta_at_fquad = 0, theta_next_at_fquad = 0;
              for (int df = 0; df < ndf_wt; ++df) {
                theta_at_fquad = theta_at_fquad + th(stencil_wt(cell, 0, df) + k) * wt_face(0, df, qp, face);
                theta_next_at_fquad =
                    theta_next_at_fquad + th(stencil_wt(cell, face + 1, df) + k) * wt_face(0, df, qp, face_next);
              }
              const S theta_av = S(0.5) * (theta_at_fquad + theta_next_at_fquad);
              for (int df2 = 0; df2 < ndf_w2; ++df2) {
                S v_dot_n = 0;
                for (int d = 0; d < 3; ++d) v_dot_n = v_dot_n + w2_face(d, df2, qp, face) * normals(d, face);
                const S flux_term = wqp_f(qp, face) * theta_av * v_dot_n;
                for (int dft = 0; dft < ndf_wt; ++dft)
                  pt2(ik, dft, df2) = pt2(ik, dft, df2) + wt_face(0, dft, qp, face) * flux_term;
              }
            }
          }
        }
      });
  psy::for_each_cell(
      "weighted_proj_2theta_bd", ncells, KOKKOS_LAMBDA(const int cell) {
        if (size_w3(cell) < 5) return;
        for (int k = 0; k < nlayers; ++k) {
          const int ik = cell * nlayers + k;
          for (int face = 0; face < 4; ++face) {
            const int face_next = adjacent(cell, face);
            for (int qp = 0; qp < nqp_f; ++qp) {
              S exner_at_fquad = 0, exner_next_at_fquad = 0;
              for (int df = 0; df < ndf_w3; ++df) {
                exner_at_fquad = exner_at_fquad + ex(stencil_w3(cell, 0, df) + k) * w3_face(0, df, qp, face);
                exner_next_at_fquad =
                    exner_next_at_fquad + ex(stencil_w3(cell, face + 1, df) + k) * w3_face(0, df, qp, face_next);
              }
              const S exner_av = S(0.5) * (exner_at_fquad + exner_next_at_fquad);
              for (int df0 = 0; df0 < ndf_wt; ++df0) {
                S normal[3];
                for (int d = 0; d < 3; ++d)
                  normal[d] = normals(d, face) * moist(map_wt(cell, df0) + k) * wt_face(0, df0, qp, face);
                for (int df2 = 0; df2 < ndf_w2; ++df2) {
                  S dot = 0;
                  for (int d = 0; d < 3; ++d) dot = dot + w2_face(d, df2, qp, face) * normal[d];
                  const S integrand = wqp_f(qp, face) * exner_av * dot;
                  p2t(ik, df2, df0) = p2t(ik, df2, df0) - integrand;
                }
              }
            }
          }
        }
      });
}

// Port of weighted_proj_theta2_vert_code: as ptheta2, in the form the
// pressure (Helmholtz) operator uses: the vertical gradient of the reference
// theta, kept at least one.
void weighted_proj_theta2_vert(const SolverOperator& ptheta2v, const SolverField& theta, const QuadratureBasis& b) {
  ops::exchange_if_dirty(theta);
  const FunctionSpace &wt = theta.fs(), &w2 = ptheta2v.fs_from();
  const auto pt2 = ptheta2v.matrix();
  const Kokkos::View<const S*> th = theta.data();
  const kernels::Dofmap map_wt = wt.dofmap();
  const int nlayers = wt.nlayers(), ndf_w2 = w2.ndf(), ndf_wt = wt.ndf(), nqp = b.nqp;
  const VerticalW2 vert(w2);
  psy::for_each_cell(
      "weighted_proj_theta2_vert", wt.mesh().last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        for (int k = 0; k < nlayers; ++k) {
          const int ik = cell * nlayers + k;
          for (int dft = 0; dft < ndf_wt; ++dft)
            for (int df2 = 0; df2 < ndf_w2; ++df2) pt2(ik, dft, df2) = 0;
          for (int p = 0; p < nqp; ++p) {
            S grad[3] = {0, 0, 0};
            for (int df = 0; df < ndf_wt; ++df)
              for (int d = 0; d < 3; ++d) grad[d] = grad[d] + th(map_wt(cell, df) + k) * b.diff_wt(d, df, p);
            grad[2] = grad[2] > S(1) ? grad[2] : S(1);
            S i1[3];
            for (int d = 0; d < 3; ++d) i1[d] = grad[d] * b.weights(p);
            for (int df2 = vert.h_vol; df2 < ndf_w2; ++df2) if (vert(df2)) {
              S i2 = 0;
              for (int d = 0; d < 3; ++d) i2 = i2 + i1[d] * b.w2(d, df2, p);
              for (int dft = 0; dft < ndf_wt; ++dft) pt2(ik, dft, df2) = pt2(ik, dft, df2) + b.wt(0, dft, p) * i2;
            }
          }
        }
      });
}

// Ports of weighted_div_code and weighted_div_bd_code: the divergence of
// (reference theta times a W2 function) tested against W3, with the term on
// the cell's side faces taken from the mean of the two cells there. Its
// transpose is the pressure gradient.
void weighted_div(const SolverOperator& div_star, const SolverField& theta_v, const QuadratureBasis& b,
                  const QuadratureFace& qf) {
  ops::exchange_if_dirty(theta_v);
  const FunctionSpace &wt = theta_v.fs(), &w2 = div_star.fs_to(), &w3 = div_star.fs_from();
  const Mesh& mesh = wt.mesh();
  const auto div = div_star.matrix();
  const Kokkos::View<const S*> th = theta_v.data();
  const kernels::Dofmap map_wt = wt.dofmap();
  const int nlayers = wt.nlayers(), ndf_w2 = w2.ndf(), ndf_w3 = w3.ndf(), ndf_wt = wt.ndf(), nqp = b.nqp;

  // Face quadrature: the basis functions on each side face.
  const kernels::FaceBasis w2_face = ops::face_basis(w2, qf), w3_face = ops::face_basis(w3, qf),
                           wt_face = ops::face_basis(wt, qf);
  const int nqp_f = qf.np;
  Kokkos::View<S***> v_dot_n_view("v_dot_n", ndf_w2, nqp_f, 4);
  Kokkos::View<S**> weights_view("wqp_f", nqp_f, 4);
  {
    const r_def normal[4][3] = {{-1.0, 0.0, 0.0}, {0.0, -1.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}};
    const auto basis = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), w2_face);
    const auto vh = Kokkos::create_mirror_view(v_dot_n_view);
    const auto wh = Kokkos::create_mirror_view(weights_view);
    for (int face = 0; face < 4; ++face)
      for (int qp = 0; qp < nqp_f; ++qp) {
        wh(qp, face) = static_cast<S>(qf.weights[face][qp]);
        for (int df = 0; df < ndf_w2; ++df) {
          r_def dot = 0.0;
          for (int d = 0; d < 3; ++d) dot = dot + basis(d, df, qp, face) * normal[face][d];
          vh(df, qp, face) = static_cast<S>(dot);
        }
      }
    Kokkos::deep_copy(v_dot_n_view, vh);
    Kokkos::deep_copy(weights_view, wh);
  }
  const Kokkos::View<const S***> v_dot_n = v_dot_n_view;
  const Kokkos::View<const S**> wqp_f = weights_view;
  const StencilDofmap& st = wt.stencil_cross(1);
  const Kokkos::View<const int***> stencil = st.dofmap;
  const Kokkos::View<const int*> stencil_size = st.local_size;
  const auto adjacent = ops::adjacent_face(mesh);


  psy::for_each_cell(
      "weighted_div", mesh.last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        for (int k = 0; k < nlayers; ++k) {
          const int ik = cell * nlayers + k;
          for (int df2 = 0; df2 < ndf_w2; ++df2)
            for (int df3 = 0; df3 < ndf_w3; ++df3) div(ik, df2, df3) = 0;
          for (int p = 0; p < nqp; ++p) {
            S theta_quad = 0, grad[3] = {0, 0, 0};
            for (int df = 0; df < ndf_wt; ++df) {
              const S t = th(map_wt(cell, df) + k);
              theta_quad = theta_quad + t * b.wt(0, df, p);
              for (int d = 0; d < 3; ++d) grad[d] = grad[d] + t * b.diff_wt(d, df, p);
            }
            for (int df3 = 0; df3 < ndf_w3; ++df3) {
              const S integrand = b.weights(p) * b.w3(0, df3, p);
              for (int df2 = 0; df2 < ndf_w2; ++df2) {
                S dot = 0;
                for (int d = 0; d < 3; ++d) dot = dot + b.w2(d, df2, p) * grad[d];
                const S div_theta_v = b.diff_w2(0, df2, p) * theta_quad + dot;
                div(ik, df2, df3) = div(ik, df2, df3) + integrand * div_theta_v;
              }
            }
          }
        }
        // The boundary part; cells without all four neighbours are skipped.
        if (stencil_size(cell) < 5) return;
        for (int k = 0; k < nlayers; ++k) {
          const int ik = cell * nlayers + k;
          for (int face = 0; face < 4; ++face) {
            const int face_next = adjacent(cell, face);
            for (int qp = 0; qp < nqp_f; ++qp) {
              S theta_at_fquad = 0, theta_next_at_fquad = 0;
              for (int df = 0; df < ndf_wt; ++df) {
                theta_at_fquad = theta_at_fquad + th(stencil(cell, 0, df) + k) * static_cast<S>(wt_face(0, df, qp, face));
                theta_next_at_fquad =
                    theta_next_at_fquad + th(stencil(cell, face + 1, df) + k) * static_cast<S>(wt_face(0, df, qp, face_next));
              }
              for (int df3 = 0; df3 < ndf_w3; ++df3)
                for (int df2 = 0; df2 < ndf_w2; ++df2) {
                  const S this_bd_term = v_dot_n(df2, qp, face) * theta_at_fquad;
                  const S next_bd_term = -v_dot_n(df2, qp, face) * theta_next_at_fquad;
                  const S integrand = wqp_f(qp, face) * static_cast<S>(w3_face(0, df3, qp, face)) * S(0.5) *
                                      (this_bd_term + next_bd_term);
                  div(ik, df2, df3) = div(ik, df2, df3) - integrand;
                }
            }
          }
        }
      });
}

// Port of compound_operator_kernel_code with tau = 1:
// compound_div = (m3_rho_star)(inverse W3 mass matrix)(div)(reference density).
void compound_operator(const SolverOperator& compound_div, const SolverOperator& m3_rho_star, const SolverOperator& div,
                       const SolverField& rho_at_u) {
  ops::exchange_if_dirty(rho_at_u);
  const auto out = compound_div.matrix();
  const Kokkos::View<const S***> mass = m3_rho_star.matrix(), diff = div.matrix();
  const Kokkos::View<const S*> field = rho_at_u.data();
  const kernels::Dofmap map2 = rho_at_u.fs().dofmap();
  const int nlayers = rho_at_u.fs().nlayers(), ndf1 = compound_div.fs_to().ndf(), ndf2 = compound_div.fs_from().ndf();
  psy::for_each_cell(
      "compound_operator", rho_at_u.fs().mesh().last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        for (int k = 0; k < nlayers; ++k) {
          const int ik = cell * nlayers + k;
          for (int df = 0; df < ndf2; ++df)
            for (int i = 0; i < ndf1; ++i) {
              // d = MATMUL(mass(ik,:,:), diff(ik,:,:)): array sections, so the
              // library's column-update loop (terms in order, fused).
              S d = 0;
              for (int l = 0; l < ndf1; ++l) d = coords::matmul_step(d, mass(ik, i, l), diff(ik, l, df));
              out(ik, i, df) = S(1) * d * field(map2(cell, df) + k);
            }
        }
      });
}

// sample_w3_to_wtheta_code_real32: Exner pressure at Wtheta nodes by linear
// interpolation in height (log-linear at the top when both values are
// positive). The weights are differences of 64-bit heights rounded to 32 bits.
void sample_w3_to_wtheta_r_solver(const SolverField& field_wt, const SolverField& field_w3, const Field& height_wt,
                                  const Field& height_w3) {
  const auto wt = field_wt.data();
  const Kokkos::View<const S*> w3 = field_w3.data();
  const kernels::ConstData hwt = height_wt.data(), hw3 = height_w3.data();
  const kernels::Dofmap map_wt = field_wt.fs().dofmap(), map_w3 = field_w3.fs().dofmap();
  const int nlayers = field_wt.fs().nlayers();
  psy::for_each_cell(
      "sample_w3_to_wtheta", field_wt.fs().mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        const int t = map_wt(cell, 0), m = map_w3(cell, 0);
        S denom = static_cast<S>(hw3(m + 1) - hw3(m));
        S upper = static_cast<S>(hwt(t) - hw3(m));
        S lower = static_cast<S>(hw3(m + 1) - hwt(t));
        wt(t) = upper / denom * w3(m + 1) + lower / denom * w3(m);
        for (int k = 1; k < nlayers; ++k) {
          denom = static_cast<S>(hw3(m + k) - hw3(m + k - 1));
          upper = static_cast<S>(hwt(t + k) - hw3(m + k - 1));
          lower = static_cast<S>(hw3(m + k) - hwt(t + k));
          wt(t + k) = upper / denom * w3(m + k) + lower / denom * w3(m + k - 1);
        }
        const int k = nlayers;
        denom = static_cast<S>(hw3(m + k - 1) - hw3(m + k - 2));
        upper = static_cast<S>(hwt(t + k) - hw3(m + k - 2));
        lower = static_cast<S>(hw3(m + k - 1) - hwt(t + k));
        S top;
        if (w3(m + k - 1) > S(0) && w3(m + k - 2) > S(0)) {
          const S log_top = upper / denom * Kokkos::log(w3(m + k - 1)) + lower / denom * Kokkos::log(w3(m + k - 2));
          top = Kokkos::exp(log_top);
        } else {
          top = upper / denom * w3(m + k - 1) + lower / denom * w3(m + k - 2);
        }
        wt(t + k) = top;
      });
  field_wt.set_dirty();
}

// Port of eliminated_theta_q22_code: the buoyancy term that eliminating
// theta analytically adds to the wind equation,
// q22(df, df2) = sum norm_u(df) (w_df . e_z) (w_df2 . grad theta) dexner/dz w / det J,
// with dtheta/dz kept at least one.
void eliminated_theta_q22(const LevelRef& L, const SolverOperator& q22, const SolverField& theta,
                          const SolverField& exner_wt, const SolverField& norm_u, const kernels::QuadratureViews& q) {
  for (const SolverField* f : {&theta, &exner_wt, &norm_u}) ops::exchange_if_dirty(*f);
  const Coordinates& c = *L.coordinates;
  const auto g = ops::make_geometry(c);
  const FunctionSpace &w2 = q22.fs_to(), &wt = theta.fs();
  const SBasis basis_w2 = solver_basis(w2, q.points, false), diff_wt = solver_basis(wt, q.points, true);
  const kernels::Basis basis_chi = c.chi[0].fs().basis_at(q.points, false);
  const kernels::Basis diff_basis_chi = c.chi[0].fs().basis_at(q.points, true);
  const auto m = q22.matrix();
  const Kokkos::View<const S*> th = theta.data(), ex = exner_wt.data(), un = norm_u.data();
  const kernels::Dofmap map_w2 = w2.dofmap(), map_wt = wt.dofmap();
  const int nlayers = w2.nlayers(), ndf_w2 = w2.ndf(), ndf_wt = wt.ndf(), nqp_h = q.nqp_h, nqp_v = q.nqp_v;
  const auto wh = q.wqp_h, wv = q.wqp_v;
  psy::for_each_cell(
      "eliminated_theta_q22", w2.mesh().last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        const int ipanel = static_cast<int>(g.panel_id(g.map_pid(cell, 0)));
        r_def chi1_e[kernels::max_ndf_chi], chi2_e[kernels::max_ndf_chi], chi3_e[kernels::max_ndf_chi];
        for (int k = 0; k < nlayers; ++k) {
          const int ik = cell * nlayers + k;
          kernels::gather_chi(g, cell, k, chi1_e, chi2_e, chi3_e);
          for (int i = 0; i < ndf_w2; ++i)
            for (int j = 0; j < ndf_w2; ++j) m(ik, i, j) = 0;
          for (int qp2 = 0; qp2 < nqp_v; ++qp2)
            for (int qp1 = 0; qp1 < nqp_h; ++qp1) {
              const int p = qp1 + qp2 * nqp_h;
              r_def jac[3][3], dj;
              coords::quadrature_coordinate_jacobian(g.transform, g.ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, basis_chi,
                                                     diff_basis_chi, p, jac, dj);
              S grad_theta[3] = {0, 0, 0}, grad_exner[3] = {0, 0, 0};
              for (int df = 0; df < ndf_wt; ++df) {
                grad_theta[2] = grad_theta[2] + th(map_wt(cell, df) + k) * diff_wt(2, df, p);
                grad_exner[2] = grad_exner[2] + ex(map_wt(cell, df) + k) * diff_wt(2, df, p);
              }
              grad_theta[2] = grad_theta[2] > S(1) ? grad_theta[2] : S(1);
              const S wt_dj = static_cast<S>(wh(qp1) * wv(qp2) / dj);
              for (int df2 = 0; df2 < ndf_w2; ++df2) {
                S dot = 0;
                for (int d = 0; d < 3; ++d) dot = dot + grad_theta[d] * basis_w2(d, df2, p);
                S grad_term[3];
                for (int d = 0; d < 3; ++d) grad_term[d] = wt_dj * dot * grad_exner[d];
                for (int df = 0; df < ndf_w2; ++df) {
                  S dot2 = 0;
                  for (int d = 0; d < 3; ++d) dot2 = dot2 + basis_w2(d, df, p) * grad_term[d];
                  m(ik, df, df2) = m(ik, df, df2) + un(map_w2(cell, df) + k) * dot2;
                }
              }
            }
        }
      });
}

// Port of eliminated_theta_q2t_code: the dependence of the wind equation on
// theta once theta is eliminated, q2t(df2, dft) = -sum norm_u (w_df2 . e_z)
// dexner/dz gamma_dft w.
void eliminated_theta_q2t(const SolverOperator& q2t, const SolverField& norm_u, const SolverField& exner_wt,
                          const QuadratureBasis& b) {
  for (const SolverField* f : {&norm_u, &exner_wt}) ops::exchange_if_dirty(*f);
  const FunctionSpace &w2 = q2t.fs_to(), &wt = q2t.fs_from();
  const auto m = q2t.matrix();
  const Kokkos::View<const S*> un = norm_u.data(), ex = exner_wt.data();
  const kernels::Dofmap map_w2 = w2.dofmap(), map_wt = wt.dofmap();
  const int nlayers = w2.nlayers(), ndf_w2 = w2.ndf(), ndf_wt = wt.ndf(), nqp = b.nqp;
  psy::for_each_cell(
      "eliminated_theta_q2t", w2.mesh().last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        for (int k = 0; k < nlayers; ++k) {
          const int ik = cell * nlayers + k;
          for (int i = 0; i < ndf_w2; ++i)
            for (int j = 0; j < ndf_wt; ++j) m(ik, i, j) = 0;
          for (int p = 0; p < nqp; ++p) {
            S dexnerdz = 0;
            for (int dft = 0; dft < ndf_wt; ++dft) dexnerdz = dexnerdz + ex(map_wt(cell, dft) + k) * b.diff_wt(2, dft, p);
            const S wt_q = b.weights(p);
            for (int dft = 0; dft < ndf_wt; ++dft) {
              const S integrand = wt_q * dexnerdz * b.wt(0, dft, p);
              for (int df2 = 0; df2 < ndf_w2; ++df2)
                m(ik, df2, dft) = m(ik, df2, dft) - un(map_w2(cell, df2) + k) * b.w2(2, df2, p) * integrand;
            }
          }
        }
      });
}

// Port of project_eliminated_theta_q32_code: the dependence of the equation
// of state on the wind through theta, M3^-1 (sigma_df, (dtheta/dz / theta) w_df2 . e_z).
void project_eliminated_theta_q32(const SolverOperator& q32, const SolverField& theta, const SolverOperator& m3_inv,
                                  const QuadratureBasis& b) {
  ops::exchange_if_dirty(theta);
  const FunctionSpace &w3 = q32.fs_to(), &w2 = q32.fs_from(), &wt = theta.fs();
  const auto m = q32.matrix();
  const Kokkos::View<const S***> minv = m3_inv.matrix();
  const Kokkos::View<const S*> th = theta.data();
  const kernels::Dofmap map_wt = wt.dofmap();
  const int nlayers = w3.nlayers(), ndf_w3 = w3.ndf(), ndf_w2 = w2.ndf(), ndf_wt = wt.ndf(), nqp = b.nqp;
  psy::for_each_cell(
      "project_eliminated_theta_q32", w3.mesh().last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        for (int k = 0; k < nlayers; ++k) {
          const int ik = cell * nlayers + k;
          S proj[kernels::max_ndf_local][kernels::max_ndf_vector];
          for (int df = 0; df < ndf_w3; ++df)
            for (int df2 = 0; df2 < ndf_w2; ++df2) proj[df][df2] = 0;
          for (int p = 0; p < nqp; ++p) {
            S theta_q = 0, dthetadz = 0;
            for (int df = 0; df < ndf_wt; ++df) {
              dthetadz = dthetadz + th(map_wt(cell, df) + k) * b.diff_wt(2, df, p);
              theta_q = theta_q + th(map_wt(cell, df) + k) * b.wt(0, df, p);
            }
            dthetadz = dthetadz > S(1) ? dthetadz : S(1);
            const S wt_q = b.weights(p);
            for (int df2 = 0; df2 < ndf_w2; ++df2) {
              const S integrand = wt_q * dthetadz / theta_q * b.w2(2, df2, p);
              for (int df = 0; df < ndf_w3; ++df) proj[df][df2] = proj[df][df2] + b.w3(0, df, p) * integrand;
            }
          }
          // MATMUL(inv_m3(ik,:,:), proj): terms in order, fused.
          for (int df = 0; df < ndf_w3; ++df)
            for (int df2 = 0; df2 < ndf_w2; ++df2) {
              S sum = 0;
              for (int l = 0; l < ndf_w3; ++l) sum = coords::matmul_step(sum, minv(ik, df, l), proj[l][df2]);
              m(ik, df, df2) = sum;
            }
        }
      });
}

// Port of elim_helmholtz_operator_code (through
// invoke_elim_helmholtz_operator_kernel_type): the pressure operator when
// theta has been eliminated analytically. As helmholtz_operator, without
// the separate theta terms: they are in q32_theta and q22.
void elim_helmholtz_operator(SiOperators& o) {
  for (const SolverField* f : std::initializer_list<const SolverField*>{&o.hb_lumped_inv, &o.u_normalisation})
    ops::exchange_if_dirty(*f);
  const FunctionSpace &w2 = o.hb_lumped_inv.fs(), &w3 = o.helmholtz[0].fs();
  const Mesh& mesh = w2.mesh();
  const auto helm_c = o.helmholtz[helm_c_i].data(), helm_n = o.helmholtz[helm_n_i].data(),
             helm_e = o.helmholtz[helm_e_i].data(), helm_s = o.helmholtz[helm_s_i].data(),
             helm_w = o.helmholtz[helm_w_i].data(), helm_u = o.helmholtz[helm_u_i].data(),
             helm_uu = o.helmholtz[helm_uu_i].data(), helm_d = o.helmholtz[helm_d_i].data(),
             helm_dd = o.helmholtz[helm_dd_i].data();
  const Kokkos::View<const S*> hb = o.hb_lumped_inv.data(), un = o.u_normalisation.data();
  const Kokkos::View<const S***> div_star = o.div_star.matrix(), m3_exner_star = o.m3_exner_star.matrix(),
                                 q32_rho = o.compound_div.matrix(), q32_theta = o.eliminated_q32_theta.matrix();
  const kernels::Dofmap map_w2 = w2.dofmap(), map_w3 = w3.dofmap();
  const auto adjacent = ops::adjacent_face(mesh);
  Kokkos::View<int**> next("cell_next", mesh.ncells_2d_with_ghost(), 4);
  {
    const auto host = Kokkos::create_mirror_view(next);
    for (int cell = 0; cell < mesh.ncells_2d_with_ghost(); ++cell)
      for (int f = 0; f < 4; ++f) host(cell, f) = mesh.cell_next(f, cell);
    Kokkos::deep_copy(next, host);
  }
  const Kokkos::View<const int**> cell_next = next;
  const int nlayers = w3.nlayers();
  const S tau_u_dt_cp = o.tau_u_dt_cp, tau_t_dt = o.tau_t_dt, tau_r_dt = o.tau_r_dt;

  psy::for_each_cell(
      "elim_helmholtz_operator", mesh.last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        enum { centre = 0, west = 1, south = 2, east = 3, north = 4, down = 5, up = 6 };
        for (int k = 0; k < nlayers; ++k) {
          const int ik = cell * nlayers + k;
          // a_op(df, e) (the W2 mask is one): -norm_u hb div_star tau_u_dt_cp
          S a_op[6][7];
          for (int df = 0; df < 6; ++df) {
            for (int e = 0; e < 7; ++e) a_op[df][e] = 0;
            const int here = map_w2(cell, df) + k;
            a_op[df][centre] = -un(here) * S(1) * hb(here) * div_star(ik, df, 0) * tau_u_dt_cp;
            for (int e = 1; e <= 4; ++e) {
              const int nb = cell_next(cell, e - 1);
              if (nb >= 0) {
                const int there = map_w2(nb, df) + k;
                a_op[df][e] = -un(there) * S(1) * hb(there) * div_star(nb * nlayers + k, df, 0) * tau_u_dt_cp;
              }
            }
            if (k > 0) a_op[df][down] = -un(here - 1) * S(1) * hb(here - 1) * div_star(ik - 1, df, 0) * tau_u_dt_cp;
            if (k < nlayers - 1) a_op[df][up] = -un(here + 1) * S(1) * hb(here + 1) * div_star(ik + 1, df, 0) * tau_u_dt_cp;
          }
          if (k == 0)
            for (int e = centre; e <= north; ++e) a_op[W2_B][e] = 0;
          if (k == 1) a_op[W2_B][down] = 0;
          if (k == nlayers - 2) a_op[W2_T][up] = 0;
          if (k == nlayers - 1)
            for (int e = centre; e <= north; ++e) a_op[W2_T][e] = 0;
          S b_op[6];
          for (int df = 0; df < 6; ++df) b_op[df] = tau_r_dt * q32_rho(ik, 0, df) + tau_t_dt * q32_theta(ik, 0, df);
          const S c_op = m3_exner_star(ik, 0, 0);
          const int i3 = map_w3(cell, 0) + k;
          helm_e(i3) = -b_op[W2_E] * a_op[adjacent(cell, W2_E)][east];
          helm_w(i3) = -b_op[W2_W] * a_op[adjacent(cell, W2_W)][west];
          helm_n(i3) = -b_op[W2_N] * a_op[adjacent(cell, W2_N)][north];
          helm_s(i3) = -b_op[W2_S] * a_op[adjacent(cell, W2_S)][south];
          helm_u(i3) = -b_op[W2_T] * a_op[W2_B][up];
          helm_d(i3) = -b_op[W2_B] * a_op[W2_T][down];
          helm_uu(i3) = 0;
          helm_dd(i3) = 0;
          helm_c(i3) = -b_op[W2_E] * a_op[W2_E][centre] - b_op[W2_W] * a_op[W2_W][centre] -
                       b_op[W2_N] * a_op[W2_N][centre] - b_op[W2_S] * a_op[W2_S][centre] -
                       b_op[W2_T] * a_op[W2_T][centre] - b_op[W2_B] * a_op[W2_B][centre];
          helm_c(i3) = helm_c(i3) + c_op;
        }
      });
  for (const SolverField& f : o.helmholtz) f.set_dirty();
}

// Port of helmholtz_operator_code: the pressure equation left when wind,
// density and potential temperature are eliminated from the linear system,
// with the wind's mass matrix replaced by its lumped diagonal. Nine values
// per cell: its own, its four neighbours', and two above and below.
void helmholtz_operator(SiOperators& o, const SolverField& t_normalisation, const SolverField* w2_mask) {
  for (const SolverField* f : std::initializer_list<const SolverField*>{&o.hb_lumped_inv, &o.u_normalisation, &t_normalisation})
    ops::exchange_if_dirty(*f);
  const FunctionSpace &w2 = o.hb_lumped_inv.fs(), &w3 = o.helmholtz[0].fs(), &wt = t_normalisation.fs();
  const Mesh& mesh = w2.mesh();
  const auto helm_c = o.helmholtz[helm_c_i].data(), helm_n = o.helmholtz[helm_n_i].data(),
             helm_e = o.helmholtz[helm_e_i].data(), helm_s = o.helmholtz[helm_s_i].data(),
             helm_w = o.helmholtz[helm_w_i].data(), helm_u = o.helmholtz[helm_u_i].data(),
             helm_uu = o.helmholtz[helm_uu_i].data(), helm_d = o.helmholtz[helm_d_i].data(),
             helm_dd = o.helmholtz[helm_dd_i].data();
  const Kokkos::View<const S*> hb = o.hb_lumped_inv.data(), un = o.u_normalisation.data(), mt_inv = t_normalisation.data();
  // The LAM's W2 mask (one elsewhere: the products below are then exact).
  if (w2_mask) ops::exchange_if_dirty(*w2_mask);
  const bool masked = w2_mask != nullptr;
  const Kokkos::View<const S*> mk = masked ? Kokkos::View<const S*>(w2_mask->data()) : un;
  const Kokkos::View<const S***> div_star = o.div_star.matrix(), ptheta2v = o.ptheta2v.matrix(),
                                 compound_div = o.compound_div.matrix(), m3_exner_star = o.m3_exner_star.matrix(),
                                 p3theta = o.p3theta.matrix();
  const kernels::Dofmap map_w2 = w2.dofmap(), map_w3 = w3.dofmap(), map_wt = wt.dofmap();
  const auto adjacent = ops::adjacent_face(mesh);
  Kokkos::View<int**> next("cell_next", mesh.ncells_2d_with_ghost(), 4);
  {
    const auto host = Kokkos::create_mirror_view(next);
    for (int cell = 0; cell < mesh.ncells_2d_with_ghost(); ++cell)
      for (int f = 0; f < 4; ++f) host(cell, f) = mesh.cell_next(f, cell);
    Kokkos::deep_copy(next, host);
  }
  const Kokkos::View<const int**> cell_next = next;
  const int nlayers = w3.nlayers();
  const S tau_u_dt_cp = o.tau_u_dt_cp, tau_t_dt = o.tau_t_dt, tau_r_dt = o.tau_r_dt;

  psy::for_each_cell(
      "helmholtz_operator", mesh.last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        // Stencil entries: the cell, its W S E N neighbours, down, up, two down, two up.
        enum { centre = 0, west = 1, south = 2, east = 3, north = 4, down = 5, up = 6, downdown = 7, upup = 8 };
        const int t_d = 0, t_u = 1;  // Wtheta dofs: bottom and top of the cell
        for (int k = 0; k < nlayers; ++k) {
          const int ik = cell * nlayers + k;
          // a_op(df, e): minus the scaled, lumped-inverse pressure gradient at
          // W2 dof df of stencil entry e.
          S a_op[6][9];
          for (int df = 0; df < 6; ++df) {
            for (int e = 0; e < 9; ++e) a_op[df][e] = 0;
            const int here = map_w2(cell, df) + k;
            a_op[df][centre] = -un(here) * (masked ? mk(here) : S(1)) * hb(here) * div_star(ik, df, 0);
            for (int e = 1; e <= 4; ++e) {
              const int nb = cell_next(cell, e - 1);
              if (nb >= 0) {
                const int there = map_w2(nb, df) + k;
                a_op[df][e] = -un(there) * (masked ? mk(there) : S(1)) * hb(there) * div_star(nb * nlayers + k, df, 0);
              }
            }
            if (k > 1) a_op[df][downdown] = -un(here - 2) * (masked ? mk(here - 2) : S(1)) * hb(here - 2) * div_star(ik - 2, df, 0);
            if (k > 0) a_op[df][down] = -un(here - 1) * (masked ? mk(here - 1) : S(1)) * hb(here - 1) * div_star(ik - 1, df, 0);
            if (k < nlayers - 1) a_op[df][up] = -un(here + 1) * (masked ? mk(here + 1) : S(1)) * hb(here + 1) * div_star(ik + 1, df, 0);
            if (k < nlayers - 2) a_op[df][upup] = -un(here + 2) * (masked ? mk(here + 2) : S(1)) * hb(here + 2) * div_star(ik + 2, df, 0);
          }
          // No flow through the bottom and top of the domain.
          if (k == 0)
            for (int e = centre; e <= north; ++e) a_op[W2_B][e] = 0;
          if (k == 1) a_op[W2_B][down] = 0;
          if (k == 2) a_op[W2_B][downdown] = 0;
          if (k == nlayers - 3) a_op[W2_T][upup] = 0;
          if (k == nlayers - 2) a_op[W2_T][up] = 0;
          if (k == nlayers - 1)
            for (int e = centre; e <= north; ++e) a_op[W2_T][e] = 0;
          for (int df = 0; df < 6; ++df)
            for (int e = 0; e < 9; ++e) a_op[df][e] = tau_u_dt_cp * a_op[df][e];

          // b_op(dft, vertical W2 dof, layer offset -1..1 stored as 0..2)
          S b_op[2][2][3];
          for (int df = 0; df < 2; ++df)
            for (int v = 0; v < 2; ++v) {
              const int i = map_wt(cell, df) + k;
              b_op[df][v][0] = k > 0 ? mt_inv(i - 1) * ptheta2v(ik - 1, df, W2_B + v) : S(0);
              b_op[df][v][1] = mt_inv(i) * ptheta2v(ik, df, W2_B + v);
              b_op[df][v][2] = k < nlayers - 1 ? mt_inv(i + 1) * ptheta2v(ik + 1, df, W2_B + v) : S(0);
              for (int l = 0; l < 3; ++l) b_op[df][v][l] = tau_t_dt * b_op[df][v][l];
            }
          const auto b = [&](const int dft, const int v, const int offset) { return b_op[dft][v][offset + 1]; };

          S ec_op[6], d_op[2];
          for (int df = 0; df < 6; ++df) ec_op[df] = -tau_r_dt * compound_div(ik, 0, df);
          for (int df = 0; df < 2; ++df) d_op[df] = -p3theta(ik, 0, df);
          const S f_op = m3_exner_star(ik, 0, 0);

          const int i3 = map_w3(cell, 0) + k;
          helm_e(i3) = ec_op[W2_E] * a_op[adjacent(cell, W2_E)][east];
          helm_w(i3) = ec_op[W2_W] * a_op[adjacent(cell, W2_W)][west];
          helm_n(i3) = ec_op[W2_N] * a_op[adjacent(cell, W2_N)][north];
          helm_s(i3) = ec_op[W2_S] * a_op[adjacent(cell, W2_S)][south];
          helm_u(i3) = ec_op[W2_T] * a_op[W2_B][up];
          helm_d(i3) = ec_op[W2_B] * a_op[W2_T][down];
          helm_uu(i3) = 0;
          helm_dd(i3) = 0;
          helm_c(i3) = ec_op[W2_E] * a_op[W2_E][centre] + ec_op[W2_W] * a_op[W2_W][centre] +
                       ec_op[W2_N] * a_op[W2_N][centre] + ec_op[W2_S] * a_op[W2_S][centre] +
                       ec_op[W2_T] * a_op[W2_T][centre] + ec_op[W2_B] * a_op[W2_B][centre];

          helm_u(i3) = helm_u(i3) +
                       d_op[t_u] * (b(t_d, t_u, 1) * a_op[W2_T][up] + b(t_d, t_d, 1) * a_op[W2_B][up] +
                                    b(t_u, t_u, 0) * a_op[W2_B][up]) +
                       d_op[t_d] * b(t_d, t_u, 0) * a_op[W2_B][up];
          helm_d(i3) = helm_d(i3) +
                       d_op[t_d] * (b(t_u, t_d, -1) * a_op[W2_B][down] + b(t_u, t_u, -1) * a_op[W2_T][down] +
                                    b(t_d, t_d, 0) * a_op[W2_T][down]) +
                       d_op[t_u] * b(t_u, t_d, 0) * a_op[W2_T][down];
          helm_uu(i3) = helm_uu(i3) + d_op[t_u] * b(t_d, t_u, 1) * a_op[W2_B][upup];
          helm_dd(i3) = helm_dd(i3) + d_op[t_d] * b(t_u, t_d, -1) * a_op[W2_T][downdown];
          helm_c(i3) = helm_c(i3) +
                       d_op[t_u] * (b(t_d, t_d, 1) * a_op[W2_T][centre] + b(t_u, t_u, 0) * a_op[W2_T][centre] +
                                    b(t_u, t_d, 0) * a_op[W2_B][centre]) +
                       d_op[t_d] * (b(t_u, t_u, -1) * a_op[W2_B][centre] + b(t_d, t_u, 0) * a_op[W2_T][centre] +
                                    b(t_d, t_d, 0) * a_op[W2_B][centre]);
          helm_c(i3) = helm_c(i3) + f_op;
        }
      });
  for (const SolverField& f : o.helmholtz) f.set_dirty();
}

}  // namespace

// Debugging aid (LFRIC_TRACE): sums of squares of operators and fields in
// the order of the instrumented Fortran (ik, then rows, then columns).
void trace_op(const std::string& name, const int level, const SolverOperator& op) {
  if (!trace_enabled()) return;
  const auto m = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), op.matrix());
  r_def sum = 0.0;
  for (std::size_t k = 0; k < m.extent(0); ++k)
    for (std::size_t i = 0; i < m.extent(1); ++i)
      for (std::size_t j = 0; j < m.extent(2); ++j) {
        const r_def v = static_cast<r_def>(m(k, i, j));
        sum = sum + v * v;
      }
  log_event("DBG op " + name + std::to_string(level + 1) + " " + fortran_z16(sum, true));
}
void trace_fld(const std::string& name, const int level, const SolverField& f) {
  if (!trace_enabled()) return;
  const auto d = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), f.data());
  r_def sum = 0.0;
  for (int i = 0; i < f.fs().last_dof_owned(); ++i) {
    const r_def v = static_cast<r_def>(d(i));
    sum = sum + v * v;
  }
  log_event("DBG fld " + name + std::to_string(level + 1) + " " + fortran_z16(sum, true));
}

// ---------------------------------------------------------------------------
// si_operators_alg_mod
// ---------------------------------------------------------------------------

void create_si_operators(Model& model, std::vector<SiOperators>& levels, const SiStepper stepper) {
  const Settings& s = model.settings;
  if (s.si.eliminate_variables != "discrete" && s.si.eliminate_variables != "analytic")
    throw std::runtime_error("gungho_model port: unknown eliminate_variables '" + s.si.eliminate_variables + "'");
  const bool analytic = s.si.eliminate_variables == "analytic";
  if (s.si.pressure_preconditioner != "tridiagonal" && s.si.pressure_preconditioner != "multigrid" &&
      !(s.si.pressure_preconditioner == "diagonal" && (model.k_h > 0 || model.k_v > 0)))
    throw std::runtime_error("gungho_model port: only the tridiagonal and multigrid pressure preconditioners (and the diagonal one above lowest order) are ported");
  if (s.si.pressure_preconditioner == "multigrid" && !s.l_multigrid)
    throw std::runtime_error("gungho_model port: the multigrid preconditioner needs l_multigrid");
  log_event("Gungho: creating si_operators", LogLevel::Debug);
  levels.resize(s.l_multigrid ? s.multigrid_chain_nitems : 1);
  for (std::size_t i = 0; i < levels.size(); ++i) {
  SiOperators& o = levels[i];
  o.level = static_cast<int>(i);
  o.stepper = stepper;
  const LevelRef L = model.level(o.level);
  const auto w2 = L.fs(FsKind::W2), w3 = L.fs(FsKind::W3), wt = L.fs(FsKind::Wtheta);
  log_event("si_ops[" + std::to_string(i + 1) + "]:creating ops", LogLevel::Debug);
  o.m3_rho_star = SolverOperator(w3, w3, "m3_rho_star");
  o.m3_exner_star = SolverOperator(w3, w3, "m3_exner_star");
  o.div_star = SolverOperator(w2, w3, "div_star");
  o.p2theta = SolverOperator(w2, wt, "p2theta");
  o.ptheta2 = SolverOperator(wt, w2, "ptheta2");
  o.ptheta2v = SolverOperator(wt, w2, "ptheta2v");
  o.p3theta = SolverOperator(w3, wt, "p3theta");
  o.compound_div = SolverOperator(w3, w2, "compound_div");
  o.rho_at_u = SolverField(w2, "rho_at_u");
  for (SolverField& f : o.tri_precon) f = SolverField(w3, "tri_precon");
  for (SolverField& f : o.helmholtz) f = SolverField(w3, "helmholtz_operator");
  o.helm_diag = SolverField(w3, "helm_diag");
  o.hb_lumped_inv = SolverField(w2, "hb_lumped_inv");
  if (analytic) {
    o.eliminated_q22 = SolverOperator(w2, w2, "eliminated_q22");
    o.eliminated_q32_theta = SolverOperator(w3, w2, "eliminated_q32_theta");
    if (i == 0) o.eliminated_q2t = SolverOperator(w2, wt, "eliminated_q2t");
  }

  // The off-centring weights times the time step, formed in 64 bits.
  switch (stepper) {
    case SiStepper::siqn:
      o.tau_u_dt_cp = static_cast<S>(s.tau_u * s.dt * s.cp);
      o.tau_t_dt = static_cast<S>(s.tau_t * s.dt);
      o.tau_r_dt = static_cast<S>(s.tau_r * s.dt);
      o.tau_tu_dt2_cp = static_cast<S>(s.tau_t * s.tau_u * (s.dt * s.dt) * s.cp);
      break;
    case SiStepper::tr:  // tau_u = gamma, tau_r = tau_t = 2 gamma
      o.tau_u_dt_cp = static_cast<S>(tr_gamma * s.dt * s.cp);
      o.tau_t_dt = static_cast<S>(2.0) * static_cast<S>(tr_gamma * s.dt);
      o.tau_r_dt = static_cast<S>(2.0) * static_cast<S>(tr_gamma * s.dt);
      o.tau_tu_dt2_cp = static_cast<S>(2.0) * static_cast<S>(tr_gamma * tr_gamma * (s.dt * s.dt) * s.cp);
      break;
    case SiStepper::bdf2:  // tau_u = gamma2, tau_r = tau_t = 1
      o.tau_u_dt_cp = static_cast<S>(tr_gamma2 * s.dt * s.cp);
      o.tau_t_dt = static_cast<S>(s.dt);
      o.tau_r_dt = static_cast<S>(s.dt);
      o.tau_tu_dt2_cp = static_cast<S>(tr_gamma2 * (s.dt * s.dt) * s.cp);
      break;
  }
  }
}

// One over the row sums of a coarse level's Wtheta mass matrix (as
// get_mm_wtheta_lumped_inv for the prime mesh).
const Field& mm_wtheta_lumped_inv(const LevelRef& L) {
  Field& inv = *L.mm_wtheta_lumped_inv;
  if (!inv.is_initialised()) {
    const auto wt = L.fs(FsKind::Wtheta);
    inv = Field(wt, "mm_wtheta_lumped_inv");
    const Field ones(wt, "ones");
    builtins::setval_c(ones, 1.0);
    builtins::setval_c(inv, 0.0);
    ops::matrix_vector(inv, ones, L.constants->mass_matrix(FsKind::Wtheta));
    const auto d = inv.data();
    psy::for_each_dof("inc_X_powint_n", wt->last_dof_annexed(), KOKKOS_LAMBDA(const int df) { d(df) = 1.0 / d(df); });
    inv.set_dirty();
  }
  return inv;
}

const Field& get_w2_normalisation(Model& model, SiOperators& o) {
  if (!o.u_normalisation_rdef.is_initialised()) {
    o.u_normalisation_rdef = compute_w2_normalisation(model.level(o.level));
    o.u_normalisation = SolverField(o.u_normalisation_rdef.fs_ptr(), "w2_normalisation_r_solver");
    builtins::real_to_real_X(o.u_normalisation, o.u_normalisation_rdef);
  }
  return o.u_normalisation_rdef;
}

const SolverField& get_wtheta_normalisation_r_solver(Model& model, SiOperators& o) {
  if (!o.t_normalisation.is_initialised()) {
    const Field& rdef = o.level == 0 ? get_mm_wtheta_lumped_inv(model) : mm_wtheta_lumped_inv(model.level(o.level));
    o.t_normalisation = SolverField(rdef.fs_ptr(), "wtheta_normalisation_r_solver");
    builtins::real_to_real_X(o.t_normalisation, rdef);
  }
  return o.t_normalisation;
}

// Port of get_w2_mass_matrix for the semi-implicit stepper: the W2 mass
// matrix with the coupling between horizontal and vertical wind removed
// ("lagged orography"), and that plus the implicit part of the Coriolis term.
// Port of damping_layer_func (compute_dl_matrix_kernel_mod).
KOKKOS_INLINE_FUNCTION r_def damping_layer_func(const r_def height, const r_def dl_strength, const r_def dl_base_height,
                                                const r_def domain_height, const r_def latitude) {
  const r_def taper_lat = 50.0 * degrees_to_radians;
  r_def height_star;
  if (Kokkos::fabs(latitude) < taper_lat)
    height_star = domain_height + (height - domain_height) * Kokkos::cos(latitude);
  else
    height_star = domain_height + (height - domain_height) * Kokkos::cos(taper_lat);
  if (height_star >= dl_base_height) {
    const r_def sn = Kokkos::sin(0.5 * PI * (height_star - dl_base_height) / (domain_height - dl_base_height));
    return dl_strength * (sn * sn);
  }
  return 0.0;
}

// Port of compute_dl_matrix_code (cells to the first halo row): the W2 mass
// matrix with the rows of the vertical wind scaled by (1 + dt mu), mu the
// damping-layer profile at each quadrature point.
void compute_dl_matrix(const Operator& mm, const LevelRef& L, const Settings& s, const r_def dt,
                       const r_def domain_height, const r_def planet_radius) {
  const Coordinates& c = *L.coordinates;
  const bool planar = !mm.fs_from().mesh().is_spherical();
  if ((c.transform.xyz && !planar) || c.transform.to_stretch)
    throw std::runtime_error("gungho_model port: the damping layer is ported for native coordinates only");
  for (const Field& f : c.chi) ops::exchange_if_dirty(f);
  ops::exchange_if_dirty(c.panel_id);
  const auto g = ops::make_geometry(c);
  const kernels::QuadratureViews& q = L.constants->quadrature();
  const FunctionSpace& fs = mm.fs_from();
  const kernels::Basis basis_w2 = fs.basis_at(q.points, false);
  const kernels::Basis basis_chi = c.chi[0].fs().basis_at(q.points, false);
  const kernels::Basis diff_basis_chi = c.chi[0].fs().basis_at(q.points, true);
  const auto m = mm.matrix();
  const int nlayers = fs.nlayers(), ndf = fs.ndf(), nqp_h = q.nqp_h, nqp_v = q.nqp_v;
  if (ndf != 6) throw std::runtime_error("gungho_model port: the damping layer is ported for lowest order only");
  const auto wh = q.wqp_h, wv = q.wqp_v;
  const r_def dl_base = s.damping_layer.dl_base, dl_str = s.damping_layer.dl_str;
  const bool by_latitude = s.damping_layer.dl_type == "latitude";
  const r_def scaled_radius = c.transform.scaled_radius;
  psy::for_each_cell(
      "compute_dl_matrix", fs.mesh().last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        const int ipanel = static_cast<int>(g.panel_id(g.map_pid(cell, 0)));
        // factor: dt for the vertical faces (the last 2 dofs at lowest order)
        r_def factor[6];
        for (int df = 0; df < 6; ++df) factor[df] = df >= 4 ? dt : 0.0;
        r_def chi1_e[kernels::max_ndf_chi], chi2_e[kernels::max_ndf_chi], chi3_e[kernels::max_ndf_chi];
        for (int k = 0; k < nlayers; ++k) {
          kernels::gather_chi(g, cell, k, chi1_e, chi2_e, chi3_e);
          const int ik = k + cell * nlayers;
          for (int i = 0; i < 6; ++i)
            for (int j = 0; j < 6; ++j) m(ik, i, j) = 0.0;
          for (int qp2 = 0; qp2 < nqp_v; ++qp2)
            for (int qp1 = 0; qp1 < nqp_h; ++qp1) {
              const int p = qp1 + qp2 * nqp_h;
              r_def jac[3][3], dj;
              coords::quadrature_coordinate_jacobian(g.transform, g.ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, basis_chi,
                                                     diff_basis_chi, p, jac, dj);
              r_def x1 = 0.0, x2 = 0.0, x3 = 0.0;
              for (int dfc = 0; dfc < g.ndf_chi; ++dfc) {
                x1 = x1 + chi1_e[dfc] * basis_chi(0, dfc, p);
                x2 = x2 + chi2_e[dfc] * basis_chi(0, dfc, p);
                x3 = x3 + chi3_e[dfc] * basis_chi(0, dfc, p);
              }
              r_def mu;
              if (planar) {  // the height is chi_3, with no latitude taper
                mu = damping_layer_func(x3, dl_str, dl_base, domain_height, 0.0);
              } else {
                // chi2llr (native, unrotated): alphabetar2llr
                r_def xx, yy, zz, lon, lat, r;
                coords::alphabetar2xyz(x1, x2, x3 + scaled_radius, ipanel, xx, yy, zz);
                idealised::xyz2llr(xx, yy, zz, lon, lat, r);
                const r_def z = r - planet_radius;
                mu = damping_layer_func(z, dl_str, dl_base, domain_height, by_latitude ? lat : 0.0);
              }
              const r_def wt = wh(qp1) * wv(qp2) / dj;
              r_def jb[6][3];
              for (int df = 0; df < 6; ++df)
                for (int i = 0; i < 3; ++i) {
                  r_def sum = 0.0;
                  for (int j = 0; j < 3; ++j) sum = coords::matmul_step(sum, jac[i][j], basis_w2(j, df, p));
                  jb[df][i] = sum;
                }
              for (int df2 = 0; df2 < 6; ++df2)
                for (int df = 0; df < 6; ++df) {
                  r_def dot = 0.0;
                  for (int i = 0; i < 3; ++i) dot = dot + jb[df][i] * jb[df2][i];
                  const r_def integrand = wt * dot;
                  m(ik, df, df2) = m(ik, df, df2) + (1.0 + factor[df] * mu) * integrand;
                }
            }
        }
      });
}

const Operator& get_mm_w2_dl(Model& model, SiOperators& o) {
  if (!o.mm_w2_dl.is_initialised()) {
    const LevelRef L = model.level(o.level);
    const Operator& mm_w2 = L.constants->mass_matrix(FsKind::W2);
    if (model.settings.dlayer_on) {
      o.mm_w2_dl = mm_w2.deep_copy("mm_w2_dl");
      // The damping acts over the stage's time step: 2 gamma dt in the TR stage.
      const r_def dt_to_use = o.stepper == SiStepper::tr ? model.settings.dt * 2.0 * tr_gamma : model.settings.dt;
      compute_dl_matrix(o.mm_w2_dl, L, model.settings, dt_to_use, model.config.extrusion.domain_height,
                        model.config.extrusion.planet_radius);
    } else {
      o.mm_w2_dl = mm_w2.deep_copy("mm_w2_dl");
    }
  }
  return o.mm_w2_dl;
}

const Operator& get_mm_w2_dl_lagged(Model& model, SiOperators& o) {
  if (!o.mm_w2_dl_lagged.is_initialised()) {
    const Operator& mm_w2 = get_mm_w2_dl(model, o);
    o.mm_w2_dl_lagged = mm_w2.deep_copy("mm_w2_dl_lagged");
    if (model.settings.lagged_orog) {
      if (model.k_h > 0 || model.k_v > 0)
        throw std::runtime_error("gungho_model port: lagged_orog is ported for lowest order only");
      const auto m = o.mm_w2_dl_lagged.matrix();
      Kokkos::parallel_for(
          "lagged_orog_operator", Kokkos::RangePolicy<>(0, static_cast<int>(m.extent(0))), KOKKOS_LAMBDA(const int ik) {
            for (int df1 = 0; df1 < 4; ++df1)
              for (int df2 = 4; df2 < 6; ++df2) {
                m(ik, df1, df2) = 0.0;
                m(ik, df2, df1) = 0.0;
              }
          });
    }
  }
  return o.mm_w2_dl_lagged;
}

const SolverOperator& get_mm_w2_si_r_solver(Model& model, SiOperators& o) {
  if (!o.mm_w2_si.is_initialised()) {
    const Settings& s = model.settings;
    const Operator& lagged = get_mm_w2_dl_lagged(model, o);
    const r_def tau_u = o.stepper == SiStepper::siqn ? s.tau_u : (o.stepper == SiStepper::tr ? tr_gamma : tr_gamma2);
    const r_def scale = s.rotating ? -tau_u * s.dt : 0.0;
    const Operator& coriolis = get_coriolis(model);
    const Operator mm_w2_si(lagged.fs_to_ptr(), lagged.fs_from_ptr(), "mm_w2_si");
    const auto out = mm_w2_si.matrix();
    const kernels::ConstMatrix x = lagged.matrix(), y = coriolis.matrix();
    const int n = static_cast<int>(x.extent(1));
    Kokkos::parallel_for(
        "operator_x_plus_ay", Kokkos::RangePolicy<>(0, static_cast<int>(x.extent(0))), KOKKOS_LAMBDA(const int ik) {
          for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) out(ik, i, j) = x(ik, i, j) + scale * y(ik, i, j);
        });
    o.mm_w2_si = mm_w2_si.copy_as<S>("mm_w2_si_r_solver");
  }
  return o.mm_w2_si;
}

void compute_si_operators_common(Model& model, std::vector<SiOperators>& levels, const Field& theta_ref,
                                 const Field& rho_ref, const Field& exner_ref) {
  const Settings& s = model.settings;
  log_event("Gungho: computing si_operators_common", LogLevel::Debug);
  const bool analytic = s.si.eliminate_variables == "analytic";
  SolverField exner(exner_ref.fs_ptr()), rho(rho_ref.fs_ptr()), theta(theta_ref.fs_ptr());
  builtins::real_to_real_X(exner, exner_ref);
  builtins::real_to_real_X(rho, rho_ref);
  builtins::real_to_real_X(theta, theta_ref);
  if (s.dry_static_adjust) sort_ref(theta);
  // moisture_in_solver: theta_v = theta * gas_law / total_mass (computed in
  // r_def, then converted); otherwise the factor is one.
  SolverField moist_dyn_factor(theta.fs_ptr());
  if (s.moisture_in_solver && s.moisture_formulation != "dry") {
    const Field factor(theta_ref.fs_ptr(), "moist_dyn_factor_rdef");
    builtins::X_divideby_Y(factor, model.moist_dyn[gas_law], model.moist_dyn[total_mass]);
    builtins::real_to_real_X(moist_dyn_factor, factor);
  } else {
    builtins::setval_c(moist_dyn_factor, 1.0);
  }

  // Quadrature with (element order + 2) points each way.
  const kernels::QuadratureViews qr(QuadratureXYoZ(model.k_h + 2, model.k_h + 2, model.k_v + 2));
  // nqp_h_exact, nqp_v_exact. As in the Fortran, only the first (finest)
  // level's equation of state sees this rule: the Fortran overwrites qr with
  // the lower order inside the level loop, so coarser levels get two points.
  const kernels::QuadratureViews qr_exact(QuadratureXYoZ(model.k_h + 3, model.k_h + 3, model.k_v + 3));
  const QuadratureFace qrf(model.k_h + 2, model.k_v + 2);
  const int nlevels = static_cast<int>(levels.size());
  for (int level = 0; level < nlevels; ++level) {
    SiOperators& o = levels[level];
    const LevelRef L = model.level(level);
    log_event("si_ops: mg level=" + std::to_string(level + 1), LogLevel::Debug);
    get_w2_normalisation(model, o);
    const SolverField theta_v(theta.fs_ptr());
    builtins::X_times_Y(theta_v, theta, moist_dyn_factor);
    // Exner pressure at Wtheta nodes (lowest order: interpolated in height).
    const SolverField exner_in_wth(theta.fs_ptr());
    if (analytic) {
      if (!o.height_w3.is_initialised()) {
        o.height_w3 = compute_height(*L.coordinates, L.fs(FsKind::W3));
        o.height_wt = compute_height(*L.coordinates, L.fs(FsKind::Wtheta));
      }
      if (model.k_h == 0 && model.k_v == 0) {
        sample_w3_to_wtheta_r_solver(exner_in_wth, exner, o.height_wt, o.height_w3);
      } else {
        // multiplicity_kernel then sample_field_kernel. LFRic passes the
        // multiplicity itself where the kernel expects its reciprocal, so a
        // level shared by two layers gets the sum of both cells' values
        // times two; ported as it is (JOURNAL.md, Finding 17).
        const SolverField multiplicity(theta.fs_ptr());
        builtins::setval_c(multiplicity, 0.0);
        {
          const auto m = multiplicity.data();
          const kernels::Dofmap map = theta.fs().dofmap();
          const int nl = theta.fs().nlayers(), ndf = theta.fs().ndf();
          psy::for_each_cell_coloured(
              "multiplicity", theta.fs().mesh(), theta.fs().mesh().last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
                for (int k = 0; k < nl; ++k)
                  for (int df = 0; df < ndf; ++df) m(map(cell, df) + k) = m(map(cell, df) + k) + S(1);
              });
          multiplicity.set_dirty();
        }
        builtins::setval_c(exner_in_wth, 0.0);
        ops::exchange_if_dirty(exner);
        ops::exchange_if_dirty(multiplicity);
        const FunctionSpace &wt = theta.fs(), &w3 = exner.fs();
        const SBasis basis_2 = solver_basis(w3, nodal_points(wt), false);
        const auto f1 = exner_in_wth.data();
        const Kokkos::View<const S*> rm = multiplicity.data(), f2 = exner.data();
        const kernels::Dofmap map1 = wt.dofmap(), map2 = w3.dofmap();
        const int nl = wt.nlayers(), ndf1 = wt.ndf(), ndf2 = w3.ndf();
        psy::for_each_cell_coloured(
            "sample_field", wt.mesh(), wt.mesh().last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
              for (int k = 0; k < nl; ++k)
                for (int df = 0; df < ndf1; ++df) {
                  S f_at_node = 0;
                  for (int d2 = 0; d2 < ndf2; ++d2) f_at_node = f_at_node + f2(map2(cell, d2) + k) * basis_2(0, d2, df);
                  const int ijk = map1(cell, df) + k;
                  f1(ijk) = f1(ijk) + f_at_node * rm(ijk);
                }
            });
        exner_in_wth.set_dirty();
      }
    }

    if (s.eos_method == "sampled")
      sample_eos_operators(o.m3_exner_star, o.m3_rho_star, o.p3theta, exner, rho, theta, s.kappa, s.rd, s.p_zero);
    else if (s.eos_method == "projected")
      project_eos_operators(L, o.m3_exner_star, o.m3_rho_star, o.p3theta, L.constants->inverse_mass_matrix_w3_r_solver(),
                            exner, rho, theta, s.kappa, s.rd, s.p_zero, level == 0 ? qr_exact : qr);
    else
      throw std::runtime_error("gungho_model port: unrecognised equation-of-state method");
    if (analytic) eliminated_theta_q22(L, o.eliminated_q22, theta, exner_in_wth, o.u_normalisation, level == 0 ? qr_exact : qr);
    if (s.l_multigrid)
      mg_flux(o.rho_at_u, rho);
    else
      sample_density_at_w2(L, o.rho_at_u, rho);

    const QuadratureBasis basis = quadrature_basis(L, qr);
    if (s.p2theta_vert)
      weighted_projections(o.p2theta, o.ptheta2, exner, theta, moist_dyn_factor, basis);
    else
      weighted_projections_full(o.p2theta, o.ptheta2, exner, theta, moist_dyn_factor, basis, qrf);
    trace_op("p2theta", level, o.p2theta);
    trace_op("ptheta2", level, o.ptheta2);
    trace_op("m3exner", level, o.m3_exner_star);
    trace_op("p3theta", level, o.p3theta);
    trace_fld("moistfac", level, moist_dyn_factor);
    trace_fld("theta_v", level, theta_v);
    weighted_div(o.div_star, theta_v, basis, qrf);
    weighted_proj_theta2_vert(o.ptheta2v, theta, basis);
    compound_operator(o.compound_div, o.m3_rho_star, L.constants->im3_div_r_solver(), o.rho_at_u);
    if (analytic) {
      if (level == 0) eliminated_theta_q2t(o.eliminated_q2t, o.u_normalisation, exner_in_wth, basis);
      if (s.eos_method != "projected")
        throw std::runtime_error("gungho_model port: analytic elimination is ported with the projected equation of state only");
      project_eliminated_theta_q32(o.eliminated_q32_theta, theta, L.constants->inverse_mass_matrix_w3_r_solver(), basis);
    }

    // Restrict the reference state to the next coarser level.
    if (level < nlevels - 1) {
      log_event("si_ops:MG restrict L" + std::to_string(level + 1) + " to L" + std::to_string(level + 2), LogLevel::Debug);
      const LevelRef C = model.level(level + 1);
      const MeshMap& map = model.coarse_levels[level]->map_to_finer;
      const auto restrict_to = [&](SolverField& f, const FsKind kind) {
        const SolverField coarse(C.fs(kind));
        ops::restrict_scalar_unweighted(coarse, f, map);
        f = coarse;
      };
      restrict_to(theta, FsKind::Wtheta);
      restrict_to(moist_dyn_factor, FsKind::Wtheta);
      restrict_to(rho, FsKind::W3);
      restrict_to(exner, FsKind::W3);
    }
  }
}

void compute_helmholtz_operators(Model& model, std::vector<SiOperators>& levels) {
  const Settings& s = model.settings;
  log_event("Gungho: computing helmholtz_operators", LogLevel::Debug);
  for (SiOperators& o : levels) {
  log_event("si_ops helmholtz: mg level=" + std::to_string(o.level + 1), LogLevel::Debug);
  const LevelRef L = model.level(o.level);
  const auto w2 = L.fs(FsKind::W2), wt = L.fs(FsKind::Wtheta);
  const SolverOperator m2_r_solver = get_mm_w2_dl_lagged(model, o).copy_as<S>("m2_r_solver");
  get_w2_normalisation(model, o);
  const SolverField& t_normalisation = get_wtheta_normalisation_r_solver(model, o);

  if (s.si.eliminate_variables == "analytic") {
    // compute_analytic_lumped_inverse_h_b_operator
    const SolverField ones(w2), m2_u(w2);
    builtins::setval_c(ones, 1.0);
    builtins::setval_c(o.hb_lumped_inv, 0.0);
    builtins::setval_c(m2_u, 0.0);
    ops::matrix_vector(o.hb_lumped_inv, ones, m2_r_solver);
    builtins::inc_X_times_Y(o.hb_lumped_inv, o.u_normalisation);
    ops::matrix_vector(m2_u, ones, o.eliminated_q22);
    builtins::inc_X_minus_bY(o.hb_lumped_inv, o.tau_tu_dt2_cp, m2_u);
    builtins::inc_X_minus_Y(o.hb_lumped_inv, m2_u);
    inc_X_powint_minus_one(o.hb_lumped_inv);
    elim_helmholtz_operator(o);
  } else {
  // The inverse of the lumped wind operator: the mass matrix plus the
  // buoyancy term that eliminating theta leaves behind.
  const SolverField ones(w2), theta_adv_term(wt);
  builtins::setval_c(ones, 1.0);
  builtins::setval_c(o.hb_lumped_inv, 0.0);
  builtins::setval_c(theta_adv_term, 0.0);
  dg_inc_matrix_vector(theta_adv_term, ones, o.ptheta2v);
  inc_aX_times_Y(o.tau_t_dt, theta_adv_term, t_normalisation);
  builtins::inc_a_times_X(o.tau_u_dt_cp, theta_adv_term);
  ops::matrix_vector(o.hb_lumped_inv, theta_adv_term, o.p2theta);
  ops::matrix_vector(o.hb_lumped_inv, ones, m2_r_solver);
  builtins::inc_X_times_Y(o.hb_lumped_inv, o.u_normalisation);
  inc_X_powint_minus_one(o.hb_lumped_inv);

  helmholtz_operator(o, t_normalisation, model.lam ? &model.lam->mask_w2_rs.at(o.level) : nullptr);
  }

  // The tridiagonal (vertical) part, for the preconditioner.
  builtins::setval_X(o.tri_precon[tri_k], o.helmholtz[helm_c_i]);
  builtins::X_plus_Y(o.tri_precon[tri_kp1], o.helmholtz[helm_u_i], o.helmholtz[helm_uu_i]);
  builtins::X_plus_Y(o.tri_precon[tri_km1], o.helmholtz[helm_d_i], o.helmholtz[helm_dd_i]);

  // LFRic normalises only with the tridiagonal preconditioner.
  if (s.si.normalise && s.si.pressure_preconditioner == "tridiagonal") {
    // Scale every row to a unit diagonal.
    builtins::setval_X(o.helm_diag, o.helmholtz[helm_c_i]);
    inc_X_powint_minus_one(o.helm_diag);
    for (const SolverField& f : o.helmholtz) builtins::inc_X_times_Y(f, o.helm_diag);
    for (const SolverField& f : o.tri_precon) builtins::inc_X_times_Y(f, o.helm_diag);
  } else {
    builtins::setval_c(o.helm_diag, 1.0);
  }
  // Fortran storage order: 1 centre, 2 N, 3 E, 4 S, 5 W, 6 up, 7 up-up, 8 down, 9 down-down.
  for (int n = 0; n < helm_size; ++n) trace_solver_field("helm_" + std::to_string(n + 1), o.helmholtz[n]);
  for (int n = 0; n < 3; ++n) trace_solver_field("tri_" + std::to_string(n + 1), o.tri_precon[n]);
  trace_solver_field("hb_lumped_inv", o.hb_lumped_inv);
  trace_solver_field("rho_at_u", o.rho_at_u);
  trace_solver_field("u_normalisation", o.u_normalisation);
  trace_solver_field("t_normalisation", t_normalisation);
  }
}

}  // namespace gungho_model
