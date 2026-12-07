// The physics pieces the Met Office single-column tests (BiP4x4, physics
// without wave dynamics) use: Galerkin projections between the dynamics and
// physics spaces (map_physics_scalars and map_physics_winds without
// sampling, set_wind's projection from cell-centred components back to W2),
// and the prescribed profile forcings of external_forcing_alg
// (temp_tend_profile_alg, vapour_forcing_profile_alg,
// wind_forcing_profile_alg).
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "apps/gungho_model/column_physics.hpp"
#include "apps/gungho_model/physics.hpp"
#include "science/kernels.hpp"
#include "science/dynamics.hpp"
#include "infrastructure/psy.hpp"
#include "science/builtins.hpp"
#include "science/coordinates.hpp"
#include "science/fem_kernels.hpp"
#include "science/mass_matrix_solver.hpp"
#include "science/operators.hpp"
#include "infrastructure/parallel.hpp"

namespace gungho_model {

using namespace lfric;
using ProfileForcing = Settings::ProfileForcing;

namespace {

using HostData = Kokkos::View<r_def*, Kokkos::HostSpace>;

HostData host_copy(const Field& f) {
  HostData h("host", f.data().extent(0));
  Kokkos::deep_copy(h, f.data());
  return h;
}
void store(const Field& f, const HostData& h) {
  Kokkos::deep_copy(f.data(), h);
  f.set_dirty();
}

// One element of MATMUL(jac, v): gfortran's library, in-order fused
// multiply-adds on this machine.
KOKKOS_INLINE_FUNCTION void matvec3(const r_def jac[3][3], const r_def v[3], r_def out[3]) {
  for (int i = 0; i < 3; ++i) {
    r_def s = 0.0;
    for (int j = 0; j < 3; ++j) s = coords::matmul_step(s, jac[i][j], v[j]);
    out[i] = s;
  }
}

void require_lowest_order(const Model& model, const char* what, const bool spherical_ok = false) {
  if (model.k_h != 0 || model.k_v != 0)
    throw std::runtime_error(std::string("gungho_model port: ") + what + " is ported at lowest order only");
  if (!model.u.fs().mesh().is_spherical() || spherical_ok) return;
  throw std::runtime_error(std::string("gungho_model port: ") + what + " is ported on planar meshes only");
}

// The inverse of a mass matrix applied to rhs (mass_matrix_solver_alg's
// direct cases at lowest order: W3 through its inverse, Wtheta by the
// tridiagonal solve).
void solve_mass_matrix(Model& model, const Field& out, const Field& rhs) {
  FemConstants& c = *model.constants;
  if (out.fs().kind() == FsKind::W3)
    ops::dg_matrix_vector(out, rhs, c.inverse_mass_matrix_w3());
  else if (out.fs().kind() == FsKind::Wtheta)
    operator_tri_solve(out, rhs, c.mass_matrix(FsKind::Wtheta));
  else
    throw std::runtime_error("gungho_model port: Galerkin projection to this space is not ported");
}

}  // namespace

// galerkin_projection_algorithm for a scalar: gp_rhs_code, then the mass
// matrix solve.
void galerkin_project_scalar(Model& model, const Field& out, const Field& in) {
  require_lowest_order(model, "the Galerkin projection of physics scalars");
  if (in.fs().kind() == out.fs().kind()) {
    builtins::setval_X(out, in);
    return;
  }
  const Coordinates& c = model.coordinates;
  const kernels::QuadratureViews& q = model.constants->quadrature();
  const Field rhs(out.fs_ptr(), "rhs");
  builtins::setval_c(rhs, 0.0);
  ops::exchange_if_dirty(in);
  const auto g = ops::make_geometry(c);
  const FunctionSpace &fo = out.fs(), &fi = in.fs(), &wx = c.chi[0].fs();
  const kernels::Basis basis = fo.basis_at(q.points, false), f_basis = fi.basis_at(q.points, false),
                       basis_chi = wx.basis_at(q.points, false), diff_basis_chi = wx.basis_at(q.points, true);
  const auto r = rhs.data();
  const kernels::ConstData f = in.data();
  const kernels::Dofmap map = fo.dofmap(), map_f = fi.dofmap();
  const int nlayers = fo.nlayers(), ndf = fo.ndf(), ndf_f = fi.ndf(), nqp_h = q.nqp_h, nqp_v = q.nqp_v;
  const auto wh = q.wqp_h, wv = q.wqp_v;
  psy::for_each_cell(
      "gp_rhs", fo.mesh().last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        const int ipanel = static_cast<int>(g.panel_id(g.map_pid(cell, 0)));
        r_def chi1_e[kernels::max_ndf_chi], chi2_e[kernels::max_ndf_chi], chi3_e[kernels::max_ndf_chi];
        r_def dj[kernels::max_nqp];
        for (int k = 0; k < nlayers; ++k) {
          kernels::gather_chi(g, cell, k, chi1_e, chi2_e, chi3_e);
          for (int p = 0; p < nqp_h * nqp_v; ++p) {
            r_def jac[3][3];
            coords::quadrature_coordinate_jacobian(g.transform, g.ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, basis_chi,
                                                   diff_basis_chi, p, jac, dj[p]);
          }
          for (int df = 0; df < ndf; ++df)
            for (int qp2 = 0; qp2 < nqp_v; ++qp2)
              for (int qp1 = 0; qp1 < nqp_h; ++qp1) {
                const int p = qp1 + qp2 * nqp_h;
                r_def rhs_cell = 0.0;
                for (int df2 = 0; df2 < ndf_f; ++df2) rhs_cell = rhs_cell + f_basis(0, df2, p) * f(map_f(cell, df2) + k);
                const int i = map(cell, df) + k;
                r(i) = r(i) + wh(qp1) * wv(qp2) * basis(0, df, p) * rhs_cell * dj[p];
              }
        }
      });
  rhs.set_dirty();
  solve_mass_matrix(model, out, rhs);
}

// galerkin_projection_algorithm for the three components of a W2 field:
// gp_vector_rhs_code (planar: the Cartesian components), then the W3 mass
// matrix solves.
void galerkin_project_wind(Model& model, const Field& u1, const Field& u2, const Field& u3, const Field& wind) {
  require_lowest_order(model, "the Galerkin projection of physics winds");
  const Coordinates& c = model.coordinates;
  const kernels::QuadratureViews& q = model.constants->quadrature();
  const std::array<Field, 3> rhs = {Field(u1.fs_ptr(), "rhs"), Field(u1.fs_ptr(), "rhs"), Field(u1.fs_ptr(), "rhs")};
  for (const Field& f : rhs) builtins::setval_c(f, 0.0);
  ops::exchange_if_dirty(wind);
  const auto g = ops::make_geometry(c);
  const FunctionSpace &fo = u1.fs(), &fi = wind.fs(), &wx = c.chi[0].fs();
  const kernels::Basis basis = fo.basis_at(q.points, false), f_basis = fi.basis_at(q.points, false),
                       basis_chi = wx.basis_at(q.points, false), diff_basis_chi = wx.basis_at(q.points, true);
  const auto r1 = rhs[0].data(), r2 = rhs[1].data(), r3 = rhs[2].data();
  const kernels::ConstData f = wind.data();
  const kernels::Dofmap map = fo.dofmap(), map_f = fi.dofmap();
  const int nlayers = fo.nlayers(), ndf = fo.ndf(), ndf_f = fi.ndf(), nqp_h = q.nqp_h, nqp_v = q.nqp_v;
  const auto wh = q.wqp_h, wv = q.wqp_v;
  psy::for_each_cell(
      "gp_vector_rhs", fo.mesh().last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        const int ipanel = static_cast<int>(g.panel_id(g.map_pid(cell, 0)));
        r_def chi1_e[kernels::max_ndf_chi], chi2_e[kernels::max_ndf_chi], chi3_e[kernels::max_ndf_chi];
        r_def dj[kernels::max_nqp], jac[kernels::max_nqp][3][3];
        for (int k = 0; k < nlayers; ++k) {
          kernels::gather_chi(g, cell, k, chi1_e, chi2_e, chi3_e);
          for (int p = 0; p < nqp_h * nqp_v; ++p)
            coords::quadrature_coordinate_jacobian(g.transform, g.ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, basis_chi,
                                                   diff_basis_chi, p, jac[p], dj[p]);
          for (int df = 0; df < ndf; ++df)
            for (int qp2 = 0; qp2 < nqp_v; ++qp2)
              for (int qp1 = 0; qp1 < nqp_h; ++qp1) {
                const int p = qp1 + qp2 * nqp_h;
                r_def u_at_quad[3] = {0.0, 0.0, 0.0};
                for (int df2 = 0; df2 < ndf_f; ++df2) {
                  const r_def x = f(map_f(cell, df2) + k);
                  for (int i = 0; i < 3; ++i) u_at_quad[i] = u_at_quad[i] + f_basis(i, df2, p) * x;
                }
                // Hdiv: MATMUL(jacobian, u) / dj; planar, so these are the
                // physical components.
                r_def ju[3];
                matvec3(jac[p], u_at_quad, ju);
                r_def u_physical[3];
                for (int i = 0; i < 3; ++i) u_physical[i] = ju[i] / dj[p];
                const r_def integrand = wh(qp1) * wv(qp2) * basis(0, df, p) * dj[p];
                const int i = map(cell, df) + k;
                r1(i) = r1(i) + integrand * u_physical[0];
                r2(i) = r2(i) + integrand * u_physical[1];
                r3(i) = r3(i) + integrand * u_physical[2];
              }
        }
      });
  for (const Field& f2 : rhs) f2.set_dirty();
  solve_mass_matrix(model, u1, rhs[0]);
  solve_mass_matrix(model, u2, rhs[1]);
  solve_mass_matrix(model, u3, rhs[2]);
}

// compute_map_u_operators_code (planar): the W2 x W3 operators that take the
// x and y components at cell centres, and the W2 x Wtheta one that takes the
// vertical component, to the right-hand side of a W2 projection.
struct WindMaps {
  Operator u_lon, u_lat, u_up;
  Field rmultiplicity;  // sampled winds only: get_rmultiplicity_fv for W2
};

namespace {

// dot_product(a, b), summed in order from zero (gfortran expands it inline).
KOKKOS_INLINE_FUNCTION r_def dot3(const r_def a[3], const r_def b[3]) {
  r_def s = 0.0;
  for (int i = 0; i < 3; ++i) s = s + a[i] * b[i];
  return s;
}

std::shared_ptr<WindMaps> build_wind_maps(Model& model);
std::shared_ptr<WindMaps> build_sample_wind_maps(Model& model);

// Cached with the physics fields; before initialise_physics (the initial
// wind) built for the one call.
std::shared_ptr<WindMaps> wind_maps(Model& model) {
  const bool sampled = model.settings.physics.sample_physics_winds;
  const auto build = [&] { return sampled ? build_sample_wind_maps(model) : build_wind_maps(model); };
  if (!model.physics) return build();
  PhysicsFields& pf = *model.physics;
  if (!pf.wind_maps) pf.wind_maps = build();
  return pf.wind_maps;
}

std::shared_ptr<WindMaps> build_wind_maps(Model& model) {
  const Coordinates& c = model.coordinates;
  const kernels::QuadratureViews& q = model.constants->quadrature();
  auto maps = std::make_shared<WindMaps>();
  const auto w2 = model.fs(FsKind::W2), w3 = model.fs(FsKind::W3), wt = model.fs(FsKind::Wtheta);
  maps->u_lon = Operator(w2, w3, "u_lon_map");
  maps->u_lat = Operator(w2, w3, "u_lat_map");
  maps->u_up = Operator(w2, wt, "u_up_map");
  const auto g = ops::make_geometry(c);
  const FunctionSpace& wx = c.chi[0].fs();
  const kernels::Basis basis_w2 = w2->basis_at(q.points, false), basis_w3 = w3->basis_at(q.points, false),
                       basis_wt = wt->basis_at(q.points, false), basis_chi = wx.basis_at(q.points, false),
                       diff_basis_chi = wx.basis_at(q.points, true);
  const auto lon = maps->u_lon.matrix(), lat = maps->u_lat.matrix(), up = maps->u_up.matrix();
  const int nlayers = w2->nlayers(), ndf_w2 = w2->ndf(), ndf_w3 = w3->ndf(), ndf_wt = wt->ndf(), nqp_h = q.nqp_h,
            nqp_v = q.nqp_v;
  const auto wh = q.wqp_h, wv = q.wqp_v;
  psy::for_each_cell(
      "compute_map_u_operators", w2->mesh().last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        const int ipanel = static_cast<int>(g.panel_id(g.map_pid(cell, 0)));
        r_def chi1_e[kernels::max_ndf_chi], chi2_e[kernels::max_ndf_chi], chi3_e[kernels::max_ndf_chi];
        for (int k = 0; k < nlayers; ++k) {
          const int ik = cell * nlayers + k;
          for (int i = 0; i < ndf_w2; ++i) {
            for (int j = 0; j < ndf_w3; ++j) lon(ik, i, j) = lat(ik, i, j) = 0.0;
            for (int j = 0; j < ndf_wt; ++j) up(ik, i, j) = 0.0;
          }
          kernels::gather_chi(g, cell, k, chi1_e, chi2_e, chi3_e);
          for (int qp2 = 0; qp2 < nqp_v; ++qp2)
            for (int qp1 = 0; qp1 < nqp_h; ++qp1) {
              const int p = qp1 + qp2 * nqp_h;
              r_def jac[3][3], dj;
              coords::quadrature_coordinate_jacobian(g.transform, g.ndf_chi, chi1_e, chi2_e, chi3_e, ipanel,
                                                     basis_chi, diff_basis_chi, p, jac, dj);
              for (int df3 = 0; df3 < ndf_w3; ++df3)
                for (int df2 = 0; df2 < ndf_w2; ++df2) {
                  const r_def b[3] = {basis_w2(0, df2, p), basis_w2(1, df2, p), basis_w2(2, df2, p)};
                  r_def jb[3];
                  matvec3(jac, b, jb);
                  const r_def lon_phys[3] = {basis_w3(0, df3, p), 0.0, 0.0};
                  const r_def lat_phys[3] = {0.0, basis_w3(0, df3, p), 0.0};
                  lon(ik, df2, df3) = lon(ik, df2, df3) + wh(qp1) * wv(qp2) * dot3(jb, lon_phys);
                  lat(ik, df2, df3) = lat(ik, df2, df3) + wh(qp1) * wv(qp2) * dot3(jb, lat_phys);
                }
              for (int dft = 0; dft < ndf_wt; ++dft)
                for (int df2 = 0; df2 < ndf_w2; ++df2) {
                  const r_def b[3] = {basis_w2(0, df2, p), basis_w2(1, df2, p), basis_w2(2, df2, p)};
                  r_def jb[3];
                  matvec3(jac, b, jb);
                  const r_def up_phys[3] = {0.0, 0.0, basis_wt(0, dft, p)};
                  up(ik, df2, dft) = up(ik, df2, dft) + wh(qp1) * wv(qp2) * dot3(jb, up_phys);
                }
            }
        }
      });
  return maps;
}


// get_u_lon_sample, get_u_lat_sample and get_u_up_sample: compute_sample_u_ops_code
// (planar). Each operator takes the cell-centred component to the six
// (broken) W2 dofs of the cell; the vertical component, in Wtheta, counts
// half for each of the four side faces.
std::shared_ptr<WindMaps> build_sample_wind_maps(Model& model) {
  const Coordinates& c = model.coordinates;
  auto maps = std::make_shared<WindMaps>();
  const auto w2 = model.fs(FsKind::W2), w3 = model.fs(FsKind::W3), wt = model.fs(FsKind::Wtheta);
  maps->u_lon = Operator(w2, w3, "u_lon_sample");
  maps->u_lat = Operator(w2, w3, "u_lat_sample");
  maps->u_up = Operator(w2, wt, "u_up_sample");
  const auto g = ops::make_geometry(c);
  const FunctionSpace& wx = c.chi[0].fs();
  std::vector<std::array<r_def, 3>> nodes(w2->ndf());
  for (int df = 0; df < w2->ndf(); ++df) nodes[df] = w2->nodal_coords(df);
  const kernels::Basis basis_chi = wx.basis_at(nodes, false), diff_basis_chi = wx.basis_at(nodes, true);
  const auto lon = maps->u_lon.matrix(), lat = maps->u_lat.matrix(), up = maps->u_up.matrix();
  const int nlayers = w2->nlayers(), ndf_w3 = w3->ndf(), ndf_wt = wt->ndf();
  // The reference cube's normals_to_faces: W, S, E, N, B, T.
  constexpr r_def normal[6][3] = {{1.0, 0.0, 0.0}, {0.0, -1.0, 0.0}, {1.0, 0.0, 0.0},
                                  {0.0, -1.0, 0.0}, {0.0, 0.0, 1.0}, {0.0, 0.0, 1.0}};
  constexpr int B = 4, T = 5;
  const bool spherical = w2->mesh().is_spherical();
  psy::for_each_cell(
      "compute_sample_u_ops", w2->mesh().last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        const int ipanel = static_cast<int>(g.panel_id(g.map_pid(cell, 0)));
        r_def chi1_e[kernels::max_ndf_chi], chi2_e[kernels::max_ndf_chi], chi3_e[kernels::max_ndf_chi];
        const r_def x_vector[3] = {1.0, 0.0, 0.0}, y_vector[3] = {0.0, 1.0, 0.0}, z_vector[3] = {0.0, 0.0, 1.0};
        for (int k = 0; k < nlayers; ++k) {
          const int ik = cell * nlayers + k;
          for (int i = 0; i < 6; ++i) {
            for (int j = 0; j < ndf_w3; ++j) lon(ik, i, j) = lat(ik, i, j) = 0.0;
            for (int j = 0; j < ndf_wt; ++j) up(ik, i, j) = 0.0;
          }
          kernels::gather_chi(g, cell, k, chi1_e, chi2_e, chi3_e);
          r_def dj[6], face_x[6], face_y[6], face_z[6];
          for (int df = 0; df < 6; ++df) {
            r_def jac[3][3], inv[3][3], jx[3], jy[3], jz[3];
            coords::pointwise_coordinate_jacobian(g.transform, g.ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, basis_chi,
                                                  diff_basis_chi, df, jac, dj[df]);
            kernels::matrix_invert_3x3(jac, inv);
            if (!spherical) {
              matvec3(inv, x_vector, jx);
              matvec3(inv, y_vector, jy);
              matvec3(inv, z_vector, jz);
            } else {
              // the (lon, lat, radial) unit vectors at this W2 point, rotated to Cartesian components
              r_def a = 0.0, b = 0.0, h = 0.0;
              for (int dfc = 0; dfc < g.ndf_chi; ++dfc) {
                a = a + basis_chi(0, dfc, df) * chi1_e[dfc];
                b = b + basis_chi(0, dfc, df) * chi2_e[dfc];
                h = h + basis_chi(0, dfc, df) * chi3_e[dfc];
              }
              r_def lon, lat, rad, vx[3], vy[3], vz[3];
              kernels::chi2llr(g.transform, a, b, h, ipanel, lon, lat, rad);
              kernels::sphere2cart_vector(x_vector, lon, lat, vx);
              kernels::sphere2cart_vector(y_vector, lon, lat, vy);
              kernels::sphere2cart_vector(z_vector, lon, lat, vz);
              matvec3(inv, vx, jx);
              matvec3(inv, vy, jy);
              matvec3(inv, vz, jz);
            }
            face_x[df] = dot3(normal[df], jx);
            face_y[df] = dot3(normal[df], jy);
            face_z[df] = dot3(normal[df], jz);
          }
          for (int df = 0; df < 6; ++df) {
            lon(ik, df, 0) = dj[df] * face_x[df];
            lat(ik, df, 0) = dj[df] * face_y[df];
          }
          for (int df = 0; df < 4; ++df)
            for (int dft = 0; dft < ndf_wt; ++dft) up(ik, df, dft) = 0.5 * dj[df] * face_z[df];
          up(ik, B, 0) = dj[B] * face_z[B];
          up(ik, T, 1) = dj[T] * face_z[T];
        }
        // Boundary conditions at the bottom and top of the column.
        const int bottom = cell * nlayers, top = bottom + nlayers - 1;
        for (int j = 0; j < ndf_w3; ++j) {
          lon(bottom, B, j) = lat(bottom, B, j) = 0.0;
          lon(top, T, j) = lat(top, T, j) = 0.0;
        }
        for (int j = 0; j < ndf_wt; ++j) {
          up(bottom, B, j) = 0.0;
          up(top, T, j) = 0.0;
        }
      });
  maps->rmultiplicity = w2_rmultiplicity_fv(model);
  return maps;
}

}  // namespace

// set_wind. Without sampling: the Galerkin projection of the cell-centred
// components (u_lon, u_lat in W3, u_up in Wtheta) to W2. With
// sample_physics_winds: each component sampled to the six (broken) W2 dofs of
// every cell (dg_matrix_vector, dg_inc_matrix_vector), then averaged onto W2
// (average_w2b_to_w2). The broken field is not stored: halo cells recompute it
// from the (exchanged) components, which is what the Fortran's halo exchange
// of the broken field delivers.
void set_wind(Model& model, const Field& u, const Field& u_lon, const Field& u_lat, const Field& u_up) {
  require_lowest_order(model, "set_wind", model.settings.physics.sample_physics_winds);
  const std::shared_ptr<WindMaps> maps = wind_maps(model);
  const WindMaps& m = *maps;
  if (model.settings.physics.sample_physics_winds) {
    if (model.settings.physics.sample_physics_winds_correction && model.u.fs().mesh().is_spherical())
      throw std::runtime_error("gungho_model port: set_wind with sample_physics_winds_correction is not ported");
    builtins::setval_c(u, 0.0);
    for (const Field* f : {&u_lon, &u_lat, &u_up, &m.rmultiplicity}) ops::exchange_if_dirty(*f);
    const auto ud = u.data();
    const kernels::ConstData xlon = u_lon.data(), xlat = u_lat.data(), xup = u_up.data(), rm = m.rmultiplicity.data();
    const auto lon = m.u_lon.matrix(), lat = m.u_lat.matrix(), up = m.u_up.matrix();
    const kernels::Dofmap map = u.fs().dofmap(), map_w3 = u_lon.fs().dofmap(), map_wt = u_up.fs().dofmap();
    const int nlayers = u.fs().nlayers(), ndf_wt = u_up.fs().ndf();
    const Mesh& mesh = u.fs().mesh();
    psy::for_each_cell_coloured(
        "average_w2b_to_w2", mesh, mesh.last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
          const auto broken = [&](const int df, const int k) {
            const int ik = cell * nlayers + k;
            r_def b = 0.0;
            b = b + lon(ik, df, 0) * xlon(map_w3(cell, 0) + k);
            b = b + lat(ik, df, 0) * xlat(map_w3(cell, 0) + k);
            for (int dft = 0; dft < ndf_wt; ++dft) b = b + up(ik, df, dft) * xup(map_wt(cell, dft) + k);
            return b;
          };
          constexpr int B = 4, T = 5;
          for (const int df : {3, 2, 1, 0})  // N, E, S, W
            for (int k = 0; k < nlayers; ++k)
              ud(map(cell, df) + k) = ud(map(cell, df) + k) + rm(map(cell, df) + k) * broken(df, k);
          ud(map(cell, B)) = broken(B, 0);
          for (int k = 1; k < nlayers; ++k) ud(map(cell, B) + k) = 0.5 * (broken(B, k) + broken(T, k - 1));
          ud(map(cell, T) + nlayers - 1) = broken(T, nlayers - 1);
        });
    u.set_dirty();
    return;
  }
  const Field r_u(u.fs_ptr(), "r_u");
  builtins::setval_c(u, 0.0);
  builtins::setval_c(r_u, 0.0);
  ops::matrix_vector(r_u, u_lon, m.u_lon);
  ops::matrix_vector(r_u, u_lat, m.u_lat);
  ops::matrix_vector(r_u, u_up, m.u_up);
  ops::enforce_bc(r_u);
  mass_matrix_solver_alg(*model.constants, model.settings.solver, u, r_u);
}

namespace {

// prof_temporal_interp: the profile at time_now, linear in time between the
// listed times (constant outside them).
std::vector<r_def> temporal_interp(const r_def time_now, const ProfileForcing& f, const std::vector<r_def>& data) {
  const int nh = f.number_heights, nt = f.number_times;
  std::vector<r_def> now(nh);
  if (nt == 1) {
    for (int k = 0; k < nh; ++k) now[k] = data[k];
    return now;
  }
  const r_def te = std::min(std::max(time_now, f.times[0]), f.times[nt - 1]);
  int ti = 1;  // Fortran's time_index
  for (; ti <= nt - 1; ++ti)
    if (f.times[ti] > te) break;
  ti = std::min(nt - 1, ti);
  const r_def tau = (te - f.times[ti - 1]) / (f.times[ti] - f.times[ti - 1]);
  for (int k = 0; k < nh; ++k) now[k] = (1.0 - tau) * data[(ti - 1) * nh + k] + tau * data[ti * nh + k];
  return now;
}

// profile_interp_code with extrapolation, over the owned cells.
void profile_interp(const Field& field, const Field& height, const std::vector<r_def>& pd,
                    const std::vector<r_def>& ph, const bool extrap = true) {
  const FunctionSpace& fs = field.fs();
  HostData out = host_copy(field);
  const HostData h = host_copy(height);
  const int n = static_cast<int>(pd.size());
  const bool reversed = ph[n - 1] < ph[0];
  const r_def coord_lowest = reversed ? ph[n - 1] : ph[0], data_at_lowest = reversed ? pd[n - 1] : pd[0];
  const r_def coord_highest = reversed ? ph[0] : ph[n - 1], data_at_highest = reversed ? pd[0] : pd[n - 1];
  const int top_df = fs.nlayers() + fs.ndf() - 2;
  for (int cell = 0; cell < fs.mesh().last_edge_cell(); ++cell)
    for (int k = 0; k <= top_df; ++k) {
      const int kp = fs.dofmap_host(cell, 0) + k;
      if (top_df + 1 == n) {
        out(kp) = pd[k];
      } else if (h(kp) <= coord_lowest) {
        if (extrap) out(kp) = data_at_lowest;
      } else if (h(kp) >= coord_highest) {
        if (extrap) out(kp) = data_at_highest;
      } else {
        int i = 0;
        for (; i < n - 1; ++i)
          if ((ph[i + 1] - h(kp)) * (h(kp) - ph[i]) >= 0.0) break;
        const r_def w = (h(kp) - ph[i]) / (ph[i + 1] - ph[i]);
        out(kp) = (1.0 - w) * pd[i] + w * pd[i + 1];
      }
    }
  store(field, out);
}

void require_height(const ProfileForcing& f, const char* name) {
  if (f.coordinate != "height")
    throw std::runtime_error(std::string("gungho_model port: ") + name + " is ported with height coordinates only");
}

// A profile (number_heights values) on a field: setval_c for one value, else
// profile_interp_code.
void set_profile(const Field& field, const Field& height, const ProfileForcing& f, const std::vector<r_def>& now,
                 const bool extrap = true) {
  if (f.number_heights == 1) {
    builtins::setval_c(field, now[0]);
    return;
  }
  profile_interp(field, height, now, std::vector<r_def>(f.heights.begin(), f.heights.begin() + f.number_heights),
                 extrap);
}

// horiz_mean_alg: each level of a W3 or Wtheta field replaced by its mean
// over the whole (global) mesh: the level is copied to a 2D field
// (extract_2d_field_code), summed over the owned dofs in order (sum_X) and
// divided by the global number of cells (set_field_to_profile_code).
void horiz_mean(Model& model, const Field& mean, const Field& field) {
  const FunctionSpace& fs = field.fs();
  const int n_vert_dofs = fs.kind() == FsKind::W3 ? fs.nlayers() : fs.nlayers() + 1;
  const auto fs2d = model.spaces.get_fs(model.meshes.twod, 0, 0, FsKind::W3);
  const HostData f = host_copy(field);
  HostData m = host_copy(mean);
  std::vector<r_def> twod(fs2d->undf(), 0.0);
  const int ncells = fs.mesh().last_edge_cell();
  const r_def mesh_size = static_cast<r_def>(model.meshes.twod->local_mesh().ncells_global);
  for (int k = 0; k < n_vert_dofs; ++k) {
    for (int cell = 0; cell < ncells; ++cell) twod[fs2d->dofmap_host(cell, 0)] = f(fs.dofmap_host(cell, 0) + k);
    r_def layer_mean = 0.0;
    for (int df = 0; df < fs2d->last_dof_owned(); ++df) layer_mean = layer_mean + twod[df];
    layer_mean = parallel::global_sum(layer_mean);
    layer_mean = layer_mean / mesh_size;
    for (int cell = 0; cell < ncells; ++cell) m(fs.dofmap_host(cell, 0) + k) = layer_mean;
  }
  store(mean, m);
}

// The relaxation schemes skip times outside the listed ones.
bool outside_times(const ProfileForcing& f, const r_def time_now) {
  return f.number_times > 1 && (time_now < f.times[0] || time_now > f.times[f.number_times - 1]);
}

// One relaxation increment, (target - mean) dt / timescale, where the target
// profile is interpolated without extrapolation (so outside it the increment
// is zero).
void relax_increment(Model& model, const Field& d, const Field& mean, const Field& height, const ProfileForcing& f,
                     const std::vector<r_def>& now) {
  if (f.number_heights == 1) {
    builtins::setval_c(d, now[0]);
  } else {
    builtins::setval_X(d, mean);
    set_profile(d, height, f, now, false);
  }
  builtins::inc_X_minus_Y(d, mean);
}

}  // namespace

// temp_tend_profile_alg: dtheta = dt * (temperature tendency) / exner.
void temp_tend_profile(Model& model, const Field& dtheta, const Field& exner_in_wth, const r_def time_now) {
  const ProfileForcing& f = model.settings.physics.temp_tend;
  require_height(f, "temp_tend");
  const std::vector<r_def> now = temporal_interp(time_now, f, f.data);
  if (f.number_heights > 1) builtins::setval_c(dtheta, 0.0);
  set_profile(dtheta, model.height_wth, f, now);
  builtins::inc_a_times_X(model.settings.dt, dtheta);
  builtins::inc_X_divideby_Y(dtheta, exner_in_wth);
}

// vapour_forcing_profile_alg: dmv_forcing += dt * (vapour tendency).
void vapour_forcing_profile(Model& model, const Field& dmv_forcing, const r_def time_now) {
  const ProfileForcing& f = model.settings.physics.vapour_forcing;
  require_height(f, "vapour_forcing");
  const std::vector<r_def> now = temporal_interp(time_now, f, f.data);
  const Field dmr_v(dmv_forcing.fs_ptr(), "dmr_v");
  set_profile(dmr_v, model.height_wth, f, now);
  builtins::inc_a_times_X(model.settings.dt, dmr_v);
  builtins::inc_X_plus_Y(dmv_forcing, dmr_v);
}

// wind_forcing_profile_alg: du = set_wind(dt * profile_u, dt * profile_v, 0).
void wind_forcing_profile(Model& model, const Field& du, const r_def time_now) {
  const ProfileForcing& f = model.settings.physics.wind_forcing_profile;
  require_height(f, "wind_forcing");
  const auto w3 = model.fs(FsKind::W3);
  const Field du_in_w3(w3, "du_in_w3"), dv_in_w3(w3, "dv_in_w3"), dw_in_wth(model.fs(FsKind::Wtheta), "dw_in_wth");
  builtins::setval_c(dw_in_wth, 0.0);
  if (f.number_heights > 1) {
    builtins::setval_c(du_in_w3, 0.0);
    builtins::setval_c(dv_in_w3, 0.0);
  }
  set_profile(du_in_w3, model.height_w3, f, temporal_interp(time_now, f, f.data));
  builtins::inc_a_times_X(model.settings.dt, du_in_w3);
  set_profile(dv_in_w3, model.height_w3, f, temporal_interp(time_now, f, f.data_v));
  builtins::inc_a_times_X(model.settings.dt, dv_in_w3);
  set_wind(model, du, du_in_w3, dv_in_w3, dw_in_wth);
}

// theta_relax_alg: dtheta_forcing += (theta profile - horizontal mean of theta) dt / timescale.
void theta_relax(Model& model, const Field& dtheta_forcing, const Field& theta, const r_def time_now) {
  const ProfileForcing& f = model.settings.physics.theta_relax;
  require_height(f, "theta_relax");
  if (outside_times(f, time_now)) return;
  const r_def relaxation_coeff = model.settings.dt / f.timescale;
  const Field mean(theta.fs_ptr(), "horiz_mean"), d(theta.fs_ptr(), "dtheta_relax");
  const std::vector<r_def> now = temporal_interp(time_now, f, f.data);
  horiz_mean(model, mean, theta);
  relax_increment(model, d, mean, model.height_wth, f, now);
  builtins::inc_a_times_X(relaxation_coeff, d);
  builtins::inc_X_plus_Y(dtheta_forcing, d);
}

// vapour_relax_alg (variable 'mr'): dmv_forcing += (profile - mean) dt / timescale.
void vapour_relax(Model& model, const Field& dmv_forcing, const Field& mr_v, const r_def time_now) {
  const ProfileForcing& f = model.settings.physics.vapour_relax;
  require_height(f, "vapour_relax");
  if (f.variable != "mr") throw std::runtime_error("gungho_model port: vapour relaxation of relative humidity is not ported");
  if (outside_times(f, time_now)) return;
  const r_def relaxation_coeff = model.settings.dt / f.timescale;
  const Field mean(dmv_forcing.fs_ptr(), "horiz_mean"), d(dmv_forcing.fs_ptr(), "dmv_relax");
  const std::vector<r_def> now = temporal_interp(time_now, f, f.data);
  horiz_mean(model, mean, mr_v);
  relax_increment(model, d, mean, model.height_wth, f, now);
  builtins::inc_a_times_X(relaxation_coeff, d);
  builtins::inc_X_plus_Y(dmv_forcing, d);
}

// wind_relax_alg: the horizontal means of the wind's cell-centred components
// relaxed to the u and v profiles; the increments projected to W2 and added
// to du_forcing.
void wind_relax(Model& model, const Field& du_forcing, const Field& u, const r_def time_now) {
  const ProfileForcing& f = model.settings.physics.wind_relax;
  require_height(f, "wind_relax");
  if (outside_times(f, time_now)) return;
  const r_def relaxation_coeff = model.settings.dt / f.timescale;
  const auto w3 = model.fs(FsKind::W3);
  const Field du_relaxation_forcing(u.fs_ptr(), "du_relaxation_forcing");
  const Field u_in_w3(w3, "u_in_w3"), v_in_w3(w3, "v_in_w3"), w_in_w3(w3, "w_in_w3");
  const Field du_relax(w3, "du_relax"), dv_relax(w3, "dv_relax"), dw_relax(model.fs(FsKind::Wtheta), "dw_relax");
  builtins::setval_c(dw_relax, 0.0);
  if (model.settings.physics.sample_physics_winds)
    throw std::runtime_error("gungho_model port: wind relaxation with sampled physics winds is not ported");
  galerkin_project_wind(model, u_in_w3, v_in_w3, w_in_w3, u);
  const std::vector<r_def> u_now = temporal_interp(time_now, f, f.data), v_now = temporal_interp(time_now, f, f.data_v);
  const Field u_mean(w3, "u_horiz_mean"), v_mean(w3, "v_horiz_mean");
  horiz_mean(model, u_mean, u_in_w3);
  horiz_mean(model, v_mean, v_in_w3);
  relax_increment(model, du_relax, u_mean, model.height_w3, f, u_now);
  builtins::inc_a_times_X(relaxation_coeff, du_relax);
  relax_increment(model, dv_relax, v_mean, model.height_w3, f, v_now);
  builtins::inc_a_times_X(relaxation_coeff, dv_relax);
  set_wind(model, du_relaxation_forcing, du_relax, dv_relax, dw_relax);
  builtins::inc_X_plus_Y(du_forcing, du_relaxation_forcing);
}

// sample_init_u_alg (smp_init_wind with the 'pw_linear' profile): u, v and
// w interpolated from the &initial_wind profiles, projected to W2.
void vertadvect_forcing(Model& model, const Field& dtheta_forcing, const Field& dmv_forcing, const Field& dmcl_forcing,
                        const Field& du_forcing, const Field& theta, const Field& mr_v, const Field& mr_cl,
                        const Field& u_in_w3, const Field& v_in_w3, const r_def time_now) {
  const ProfileForcing& f = model.settings.physics.vertadvect;
  require_height(f, "vertadvect_forcing");
  const r_def dt = model.settings.dt;
  const std::vector<r_def> w_now = temporal_interp(time_now, f, f.data);
  const auto wth = model.fs(FsKind::Wtheta), w3 = model.fs(FsKind::W3);
  const int nl = wth->nlayers();
  const int ncells = wth->mesh().last_edge_cell();
  const Field w_rholev(w3, "w_rholev"), w_thlev(wth, "w_thlev");
  const HostData height_wth = host_copy(model.height_wth), height_w3 = host_copy(model.height_w3);
  set_profile(w_rholev, model.height_w3, f, w_now);
  {
    const HostData w = host_copy(w_rholev);
    // vertadvect_kernel on theta, the vapour and the liquid: the mean's increment, added to the forcing
    const auto one = [&](const Field& state, const Field& forcing) {
      const Field mean(wth, "field_mean"), inc(wth, "dvertadv");
      horiz_mean(model, mean, state);
      const HostData fld = host_copy(mean);
      HostData out = host_copy(inc);
      for (int cell = 0; cell < ncells; ++cell) {
        const int mw = wth->dofmap_host(cell, 0), m3 = w3->dofmap_host(cell, 0);
        for (int k = 0; k <= nl - 1; ++k) {
          const int kth = mw + k, k3 = m3 + k;
          out(kth) = 0.0;
          if (w(k3) < 0.0)
            out(kth) = -(((dt * (fld(kth + 1) - fld(kth))) * w(k3)) / (height_wth(kth + 1) - height_wth(kth)));
          else
            out(kth + 1) = -(((dt * (fld(kth + 1) - fld(kth))) * w(k3)) / (height_wth(kth + 1) - height_wth(kth)));
        }
        out(mw + nl) = out(mw + nl - 1);
      }
      store(inc, out);
      builtins::inc_X_plus_Y(forcing, inc);
    };
    one(theta, dtheta_forcing);
    one(mr_v, dmv_forcing);
    one(mr_cl, dmcl_forcing);
  }
  set_profile(w_thlev, model.height_wth, f, w_now);
  const HostData wt = host_copy(w_thlev);
  const Field du_in_w3(w3, "du_in_w3"), dv_in_w3(w3, "dv_in_w3"), dw_in_wth(wth, "dw_in_wth");
  builtins::setval_c(du_in_w3, 0.0);
  builtins::setval_c(dv_in_w3, 0.0);
  builtins::setval_c(dw_in_wth, 0.0);
  const auto wind = [&](const Field& state, const Field& inc) {
    const Field mean(w3, "field_mean");
    horiz_mean(model, mean, state);
    const HostData fld = host_copy(mean);
    HostData out = host_copy(inc);
    for (int cell = 0; cell < ncells; ++cell) {
      const int mw = wth->dofmap_host(cell, 0), m3 = w3->dofmap_host(cell, 0);
      for (int k = 0; k <= nl - 2; ++k) {
        const int k3 = m3 + k, kth = mw + k;
        if (wt(kth + 1) < 0.0)
          out(k3) = -(((dt * wt(kth + 1)) * (fld(k3 + 1) - fld(k3))) / (height_w3(k3 + 1) - height_w3(k3)));
        else
          out(k3 + 1) = -(((dt * wt(kth + 1)) * (fld(k3 + 1) - fld(k3))) / (height_w3(k3 + 1) - height_w3(k3)));
      }
      const int k3 = m3 + nl - 1;
      out(k3) = out(k3 - 1);
    }
    store(inc, out);
  };
  wind(u_in_w3, du_in_w3);
  wind(v_in_w3, dv_in_w3);
  const Field du_vertadv(du_forcing.fs_ptr(), "du_vertadv");
  set_wind(model, du_vertadv, du_in_w3, dv_in_w3, dw_in_wth);
  builtins::inc_X_plus_Y(du_forcing, du_vertadv);
}

void sample_init_u(Model& model) {
  const Settings& s = model.settings;
  const auto w3 = model.fs(FsKind::W3);
  const Field u_in_w3(w3, "u_in_w3"), v_in_w3(w3, "v_in_w3"), w_in_wth(model.fs(FsKind::Wtheta), "w_in_wth");
  const Settings::PwLinearWind& p = s.pw_linear;
  const int nuv = static_cast<int>(p.heights_uv.size()), nw = static_cast<int>(p.heights_w.size());
  if (nuv == 1) {
    builtins::setval_c(u_in_w3, p.data_u[0]);
    builtins::setval_c(v_in_w3, p.data_v[0]);
  } else {
    const r_def rmdi = -32768.0 * 32768.0;
    builtins::setval_c(u_in_w3, rmdi);
    profile_interp(u_in_w3, model.height_w3, p.data_u, p.heights_uv);
    builtins::setval_c(v_in_w3, rmdi);
    profile_interp(v_in_w3, model.height_w3, p.data_v, p.heights_uv);
  }
  if (nw == 1) {
    builtins::setval_c(w_in_wth, p.data_w[0]);
  } else {
    builtins::setval_c(w_in_wth, -32768.0 * 32768.0);
    profile_interp(w_in_wth, model.height_wth, p.data_w, p.heights_w);
  }
  set_wind(model, model.u, u_in_w3, v_in_w3, w_in_wth);
}

// geostrophic_forcing_alg: the Coriolis force of the departure from a
// geostrophic wind, du = -dt f (v - v_g), dv = dt f (u - u_g), on an f-plane.
void geostrophic_forcing(Model& model, const Field& du, const r_def time_now) {
  const Settings& s = model.settings;
  const ProfileForcing& f = s.physics.geostrophic;
  require_height(f, "geostrophic_forcing");
  const r_def dt_f3 = 2.0 * s.dt * s.omega * std::sin(s.f_lat);
  const r_def minus_dt_f3 = -dt_f3;
  const auto w3 = model.fs(FsKind::W3);
  const Field du_in_w3(w3, "du_in_w3"), dv_in_w3(w3, "dv_in_w3"), dw_in_wth(model.fs(FsKind::Wtheta), "dw_in_wth");
  builtins::setval_c(dw_in_wth, 0.0);
  const std::vector<r_def> u_now = temporal_interp(time_now, f, f.data), v_now = temporal_interp(time_now, f, f.data_v);
  set_profile(du_in_w3, model.height_w3, f, v_now);
  set_profile(dv_in_w3, model.height_w3, f, u_now);
  if (!s.use_wavedynamics) {
    const PhysicsFields& pf = *model.physics;
    builtins::inc_X_minus_Y(du_in_w3, pf.v_in_w3);
    builtins::inc_X_minus_Y(dv_in_w3, pf.u_in_w3);
  }
  builtins::inc_a_times_X(minus_dt_f3, du_in_w3);
  builtins::inc_a_times_X(dt_f3, dv_in_w3);
  set_wind(model, du, du_in_w3, dv_in_w3, dw_in_wth);
}

}  // namespace gungho_model
