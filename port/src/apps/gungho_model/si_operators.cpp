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
#include "apps/gungho_model/si_operators_kernels.hpp"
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
// x = x ** (-1), as the Fortran's integer power does it.
template <class Real>
void inc_X_powint_minus_one(const FieldT<Real>& x) {
  builtins::inc_X_powint_n(x, -1);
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
  psy::invoke(kernels::multiplicity_kernel{}, multiplicity);
  return multiplicity;
}

// Port of get_normalisation for W2 (w2_normalisation_kernel): one over the
// physical length of each W2 basis function at its own node.
Field compute_w2_normalisation(const LevelRef& L) {
  const auto w2 = L.fs(FsKind::W2);
  const Coordinates& c = *L.coordinates;
  const Field multiplicity = nodal_multiplicity(w2);
  const Field normalisation(w2, "w2_normalisation");
  builtins::setval_c(normalisation, 0.0);
  psy::invoke(siop::w2_normalisation_kernel{c.transform}, normalisation, c.chi, c.panel_id, multiplicity);
  inc_X_powint_minus_one(normalisation);
  return normalisation;
}

// Port of sort_ref_kernel: makes the reference potential temperature of each
// column increase with height (an insertion sort).
void sort_ref(const SolverField& theta) { psy::invoke(siop::sort_ref_kernel<S>{}, theta); }

// Port of sample_eos_operators_code: the equation of state linearised about
// the reference state, sampled at the W3 nodes.
void sample_eos_operators(const SolverOperator& m3_exner_star, const SolverOperator& m3_rho_star,
                          const SolverOperator& p3theta, const SolverField& exner, const SolverField& rho,
                          const SolverField& theta, const r_def kappa, const r_def rd, const r_def p_zero) {
  psy::invoke(siop::sample_eos_operators_kernel<S>{}, m3_exner_star, m3_rho_star, p3theta, exner, rho, theta, kappa,
              rd, p_zero);
}

// Port of project_eos_operators_code (lowest order): the linearised equation
// of state projected onto W3 with quadrature, in solver precision, times
// the inverse W3 mass matrix.
void project_eos_operators(const LevelRef& L, const SolverOperator& m3_exner_star, const SolverOperator& m3_rho_star,
                           const SolverOperator& p3theta, const SolverOperator& m3_inv, const SolverField& exner,
                           const SolverField& rho, const SolverField& theta, const r_def kappa, const r_def rd,
                           const r_def p_zero, const kernels::QuadratureViews& q) {
  const Coordinates& c = *L.coordinates;
  const bool planar = !exner.fs().mesh().is_spherical();
  if ((c.transform.xyz && !planar) || c.transform.to_stretch)
    throw std::runtime_error("gungho_model port: the projected equation of state is ported for native coordinates only");
  ops::check_coordinates(c);
  if (exner.fs().ndf() > kernels::max_ndf_local || theta.fs().ndf() > kernels::max_ndf_local)
    throw std::runtime_error("project_eos_operators: element order too high");
  psy::invoke(siop::project_eos_operators_kernel<S>{static_cast<S>(c.transform.scaled_radius), planar}, m3_exner_star,
              m3_rho_star, p3theta, m3_inv, exner, rho, theta, c.chi, c.panel_id, kappa, rd, p_zero, q);
}

// Port of sample_flux_code with a wind of one: the reference density at
// each W2 node, the mean of the cells that share it.
// Port of mg_flux_code (used whenever l_multigrid is set): the reference
// density at each W2 node as half of each neighbouring cell's value, added.
void mg_flux(const SolverField& rho_at_u, const SolverField& rho) {
  builtins::setval_c(rho_at_u, 0.0);
  psy::invoke(siop::mg_flux_kernel<S>{}, rho_at_u, rho);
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
  psy::invoke(siop::sample_flux_kernel<S>{}, rho_at_u, ones, rmultiplicity, rho);
}

// Dofs of a lowest-order W2 cell: the faces W, S, E, N, bottom, top.
enum { W2_W = 0, W2_S = 1, W2_E = 2, W2_N = 3, W2_B = 4, W2_T = 5 };

// Ports of weighted_proj_2thetav_code and weighted_proj_theta2v_code (two
// invokes, as in the Fortran): only the vertical W2 dofs take part.
//   p2theta: Wtheta -> W2, the pressure gradient's dependence on theta
//   ptheta2: W2 -> Wtheta, the advection of the reference theta by the wind
void weighted_projections(const SolverOperator& p2theta, const SolverOperator& ptheta2, const SolverField& exner,
                          const SolverField& theta, const SolverField& moist_dyn_factor,
                          const kernels::QuadratureViews& q) {
  const int k_h = p2theta.fs_to().element_order_h(), k_v = p2theta.fs_to().element_order_v();
  psy::invoke(siop::weighted_proj_2thetav_kernel<S>{}, p2theta, exner, moist_dyn_factor, k_h, k_v, q);
  psy::invoke(siop::weighted_proj_theta2v_kernel<S>{}, ptheta2, theta, k_h, k_v, q);
}

// Ports of weighted_proj_2theta_code, weighted_proj_theta2_code and their
// boundary parts (weighted_proj_theta2_bd_code, weighted_proj_2theta_bd_code):
// the same two operators as weighted_projections, with every W2 dof, for
// p2theta_vert = false. On the side faces exner and theta are the mean of the
// two cells there; cells without all four neighbours skip that part.
void weighted_projections_full(const SolverOperator& p2theta, const SolverOperator& ptheta2, const SolverField& exner,
                               const SolverField& theta, const SolverField& moist_dyn_factor,
                               const kernels::QuadratureViews& q, const QuadratureFace& qf) {
  // invoke_14: exner and theta are read with a depth-1 stencil from halo cells.
  if (exner.is_dirty(2)) exner.halo_exchange(2);
  ops::exchange_if_dirty(moist_dyn_factor);
  if (theta.is_dirty(2)) theta.halo_exchange(2);
  const FunctionSpace &w3 = exner.fs(), &wt = theta.fs(), &w2 = p2theta.fs_to();
  const Mesh& mesh = w3.mesh();
  const auto p2t = p2theta.matrix(), pt2 = ptheta2.matrix();
  const Kokkos::View<const S*> ex = exner.data(), th = theta.data(), moist = moist_dyn_factor.data();
  const kernels::Dofmap map_w3 = w3.dofmap(), map_wt = wt.dofmap();
  const int nlayers = w3.nlayers(), ndf_w2 = w2.ndf(), ndf_w3 = w3.ndf(), ndf_wt = wt.ndf();
  const int ncells = mesh.last_halo_cell(1);
  psy::invoke(siop::weighted_proj_2theta_kernel<S>{}, p2theta, exner, moist_dyn_factor, q);
  psy::invoke(siop::weighted_proj_theta2_kernel<S>{}, ptheta2, theta, q);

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
void weighted_proj_theta2_vert(const SolverOperator& ptheta2v, const SolverField& theta,
                               const kernels::QuadratureViews& q) {
  const int k_h = ptheta2v.fs_from().element_order_h(), k_v = ptheta2v.fs_from().element_order_v();
  psy::invoke(siop::weighted_proj_theta2_vert_kernel<S>{}, ptheta2v, theta, k_h, k_v, q);
}

// Ports of weighted_div_code (an invoke) and weighted_div_bd_code (a face-quadrature loop): the divergence of
// (reference theta times a W2 function) tested against W3, with the term on
// the cell's side faces taken from the mean of the two cells there. Its
// transpose is the pressure gradient.
void weighted_div(const SolverOperator& div_star, const SolverField& theta_v, const kernels::QuadratureViews& q,
                  const QuadratureFace& qf) {
  // weighted_div (invoke "cell_and_boundary_kernels_vert"), then weighted_div_bd.
  psy::invoke(siop::weighted_div_kernel<S>{}, div_star, theta_v, q);
  // The boundary kernel reads theta_v with a stencil from the cells of the depth-1 halo it loops over:
  // the generated code exchanges to depth 2 (si_operators_alg_mod_psy.f90:1901).
  if (theta_v.is_dirty(2)) theta_v.halo_exchange(2);
  const FunctionSpace &wt = theta_v.fs(), &w2 = div_star.fs_to(), &w3 = div_star.fs_from();
  const Mesh& mesh = wt.mesh();
  const auto div = div_star.matrix();
  const Kokkos::View<const S*> th = theta_v.data();
  const kernels::Dofmap map_wt = wt.dofmap();
  const int nlayers = wt.nlayers(), ndf_w2 = w2.ndf(), ndf_w3 = w3.ndf(), ndf_wt = wt.ndf();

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
      "weighted_div_bd", mesh.last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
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
  psy::invoke(siop::compound_operator_kernel<S>{}, compound_div, m3_rho_star, div, rho_at_u, S(1));
}

// sample_w3_to_wtheta_code_real32: Exner pressure at Wtheta nodes by linear
// interpolation in height (log-linear at the top when both values are
// positive). The weights are differences of 64-bit heights rounded to 32 bits.
void sample_w3_to_wtheta_r_solver(const SolverField& field_wt, const SolverField& field_w3, const Field& height_wt,
                                  const Field& height_w3) {
  psy::invoke(siop::sample_w3_to_wtheta_kernel<S>{}, field_wt, field_w3, height_wt, height_w3);
}

// Port of eliminated_theta_q22_code: the buoyancy term that eliminating
// theta analytically adds to the wind equation,
// q22(df, df2) = sum norm_u(df) (w_df . e_z) (w_df2 . grad theta) dexner/dz w / det J,
// with dtheta/dz kept at least one.
void eliminated_theta_q22(const LevelRef& L, const SolverOperator& q22, const SolverField& theta,
                          const SolverField& exner_wt, const SolverField& norm_u, const kernels::QuadratureViews& q) {
  const Coordinates& c = *L.coordinates;
  ops::check_coordinates(c);
  psy::invoke(siop::eliminated_theta_q22_kernel<S>{c.transform}, q22, theta, exner_wt, norm_u, c.chi, c.panel_id, q);
}

// Port of eliminated_theta_q2t_code: the dependence of the wind equation on
// theta once theta is eliminated, q2t(df2, dft) = -sum norm_u (w_df2 . e_z)
// dexner/dz gamma_dft w.
void eliminated_theta_q2t(const SolverOperator& q2t, const SolverField& norm_u, const SolverField& exner_wt,
                          const kernels::QuadratureViews& q) {
  psy::invoke(siop::eliminated_theta_q2t_kernel<S>{}, q2t, norm_u, exner_wt, q);
}

// Port of project_eliminated_theta_q32_code: the dependence of the equation
// of state on the wind through theta, M3^-1 (sigma_df, (dtheta/dz / theta) w_df2 . e_z).
void project_eliminated_theta_q32(const SolverOperator& q32, const SolverField& theta, const SolverOperator& m3_inv,
                                  const kernels::QuadratureViews& q) {
  psy::invoke(siop::project_eliminated_theta_q32_kernel<S>{}, q32, theta, m3_inv, q);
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
    builtins::inc_X_powint_n(inv, -1);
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
        psy::invoke(siop::multiplicity_kernel<S>{}, multiplicity);
        builtins::setval_c(exner_in_wth, 0.0);
        psy::invoke(siop::sample_field_kernel<S>{}, exner_in_wth, multiplicity, exner);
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

    if (s.p2theta_vert)
      weighted_projections(o.p2theta, o.ptheta2, exner, theta, moist_dyn_factor, qr);
    else
      weighted_projections_full(o.p2theta, o.ptheta2, exner, theta, moist_dyn_factor, qr, qrf);
    trace_op("p2theta", level, o.p2theta);
    trace_op("ptheta2", level, o.ptheta2);
    trace_op("m3exner", level, o.m3_exner_star);
    trace_op("p3theta", level, o.p3theta);
    trace_fld("moistfac", level, moist_dyn_factor);
    trace_fld("theta_v", level, theta_v);
    weighted_div(o.div_star, theta_v, qr, qrf);
    weighted_proj_theta2_vert(o.ptheta2v, theta, qr);
    compound_operator(o.compound_div, o.m3_rho_star, L.constants->im3_div_r_solver(), o.rho_at_u);
    if (analytic) {
      if (level == 0) eliminated_theta_q2t(o.eliminated_q2t, o.u_normalisation, exner_in_wth, qr);
      if (s.eos_method != "projected")
        throw std::runtime_error("gungho_model port: analytic elimination is ported with the projected equation of state only");
      project_eliminated_theta_q32(o.eliminated_q32_theta, theta, L.constants->inverse_mass_matrix_w3_r_solver(), qr);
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
