// Port of conservation_algorithm (conservation_algorithm_mod): the global
// mass, energy, axial angular momentum and entropy budgets LFRic logs with
// write_conservation_diag, from compute_energetics_kernel,
// compute_entropy_kernel and compute_total_aam_kernel (finite-element
// integrals with element order + 3 quadrature points, summed with sum_X).
#include "apps/gungho_model/physics.hpp"

#include <Kokkos_Core.hpp>
#include <cmath>
#include <stdexcept>
#include <string>

#include "apps/gungho_model/gungho_model.hpp"
#include "infrastructure/fortran_format.hpp"
#include "infrastructure/log.hpp"
#include "science/builtins.hpp"
#include "science/coordinates.hpp"
#include "science/fem_kernels.hpp"
#include "science/operators.hpp"

namespace gungho_model {

using namespace lfric;

namespace {

// cart2sphere_vector (coord_transform_mod), as written there.
KOKKOS_INLINE_FUNCTION void cart2sphere_vector(const r_def x[3], const r_def c[3], r_def s[3]) {
  const r_def t = x[0] * x[0] + x[1] * x[1];
  const r_def r = Kokkos::sqrt(t + x[2] * x[2]);
  s[0] = (-x[0 + 1] * c[0] + x[0] * c[1]) / t;
  s[1] = (-x[0] * x[2] * c[0] - x[1] * x[2] * c[1] + t * c[2]) / (r * r * Kokkos::sqrt(t));
  s[2] = (x[0] * c[0] + x[1] * c[1] + x[2] * c[2]) / r;
  const r_def phi = 0.5 * PI - Kokkos::acos(x[2] / r);
  s[0] = s[0] * r * Kokkos::cos(phi);
  s[1] = s[1] * r;
}

KOKKOS_INLINE_FUNCTION void cross_product(const r_def x[3], const r_def y[3], r_def z[3]) {
  z[0] = x[1] * y[2] - x[2] * y[1];
  z[1] = x[2] * y[0] - x[0] * y[2];
  z[2] = x[0] * y[1] - x[1] * y[0];
}

// One element of MATMUL(jac, v) (gfortran's library: in-order fused
// multiply-adds on this machine).
KOKKOS_INLINE_FUNCTION void matvec3(const r_def jac[3][3], const r_def v[3], r_def out[3]) {
  for (int i = 0; i < 3; ++i) {
    r_def s = 0.0;
    for (int j = 0; j < 3; ++j) s = coords::matmul_step(s, jac[i][j], v[j]);
    out[i] = s;
  }
}

r_def sum_x(const Field& f) {
  const Field ones(f.fs_ptr(), "ones");
  builtins::setval_c(ones, 1.0);
  return builtins::X_innerproduct_Y(f, ones);
}

}  // namespace

void conservation_algorithm(Model& model) {
  const Settings& s = model.settings;
  const Coordinates& c = model.coordinates;
  if (c.transform.xyz || c.transform.to_stretch)
    throw std::runtime_error("gungho_model port: conservation diagnostics are ported for native coordinates only");
  if (s.moisture_formulation != "dry")
    throw std::runtime_error("gungho_model port: conservation diagnostics are ported for dry runs only");
  FemConstants& fc = *model.constants;
  const kernels::QuadratureViews& q = fc.quadrature();  // element order + 3 points
  const auto w3 = model.fs(FsKind::W3);
  const FunctionSpace &w2 = model.u.fs(), &wt = model.theta.fs(), &wx = c.chi[0].fs();

  // compute_total_mass_alg (finite-element method)
  const Field mass(w3, "mass");
  ops::dg_matrix_vector(mass, model.rho, fc.mass_matrix(FsKind::W3));
  const r_def total_mass = sum_x(mass);

  std::array<Field, 8> out;  // kinetic_uv, kinetic_w, potential, internal, moist_int, entropy_phys, entropy_dyn, aam
  for (Field& f : out) {
    f = Field(w3, "conservation");
    builtins::setval_c(f, 0.0);
  }
  const Field& geopotential = get_geopotential(model);
  for (const Field* f : std::initializer_list<const Field*>{&model.u, &model.rho, &model.exner, &model.theta, &geopotential})
    ops::exchange_if_dirty(*f);
  for (const Field& f : c.chi) ops::exchange_if_dirty(f);
  ops::exchange_if_dirty(c.panel_id);
  const auto g = ops::make_geometry(c);
  const kernels::Basis basis_w3 = w3->basis_at(q.points, false), basis_wt = wt.basis_at(q.points, false),
                       basis_w2 = w2.basis_at(q.points, false), basis_chi = wx.basis_at(q.points, false),
                       diff_basis_chi = wx.basis_at(q.points, true);
  const kernels::ConstData u = model.u.data(), rho = model.rho.data(), exner = model.exner.data(),
                           theta = model.theta.data(), phi = geopotential.data();
  const auto ke_uv = out[0].data(), ke_w = out[1].data(), pot = out[2].data(), inte = out[3].data(),
             moist = out[4].data(), e_phys = out[5].data(), e_dyn = out[6].data(), aam = out[7].data();
  const kernels::Dofmap map_w3 = w3->dofmap(), map_wt = wt.dofmap(), map_w2 = w2.dofmap();
  const int nlayers = w3->nlayers(), nqp_h = q.nqp_h, nqp_v = q.nqp_v, ndf_w2 = w2.ndf(), ndf_wt = wt.ndf();
  const auto wh = q.wqp_h, wv = q.wqp_v;
  const r_def cv = s.cp - s.rd;
  const r_def Lv = 2.501e6, Lf = 0.334e6;  // latent heats of condensation and fusion
  const r_def omega = s.gw.scaled_omega, radius = c.transform.scaled_radius;

  psy::for_each_cell(
      "conservation", w3->mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        const int ipanel = static_cast<int>(g.panel_id(g.map_pid(cell, 0)));
        r_def chi1_e[kernels::max_ndf_chi], chi2_e[kernels::max_ndf_chi], chi3_e[kernels::max_ndf_chi];
        r_def uv_at_quad[3] = {0.0, 0.0, 0.0}, w_at_quad[3] = {0.0, 0.0, 0.0};
        for (int k = 0; k < nlayers; ++k) {
          kernels::gather_chi(g, cell, k, chi1_e, chi2_e, chi3_e);
          const int i3 = map_w3(cell, 0) + k;
          r_def kuv = 0.0, kw = 0.0, kp = 0.0, ki = 0.0, km = 0.0, ep = 0.0, ed = 0.0, am_sum = 0.0;
          for (int qp2 = 0; qp2 < nqp_v; ++qp2)
            for (int qp1 = 0; qp1 < nqp_h; ++qp1) {
              const int p = qp1 + qp2 * nqp_h;
              r_def jac[3][3], dj;
              coords::quadrature_coordinate_jacobian(g.transform, g.ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, basis_chi,
                                                     diff_basis_chi, p, jac, dj);
              // compute_energetics_code
              const r_def rho_q = 0.0 + rho(i3) * basis_w3(0, 0, p);
              const r_def exner_q = 0.0 + exner(i3) * basis_w3(0, 0, p);
              const r_def phi_q = 0.0 + phi(i3) * basis_w3(0, 0, p);
              r_def theta_q = 0.0, mr_l = 0.0, mr_i = 0.0;
              for (int df = 0; df < ndf_wt; ++df) {
                theta_q = theta_q + theta(map_wt(cell, df) + k) * basis_wt(0, df, p);
                mr_l = mr_l + (0.0 + 0.0) * basis_wt(0, df, p);
                mr_i = mr_i + (0.0 + 0.0 + 0.0) * basis_wt(0, df, p);
              }
              const r_def temperature_term = cv * exner_q * theta_q;
              const r_def moisture_term = -(Lv * mr_l + (Lv + Lf) * mr_i);
              r_def u_q[3] = {0.0, 0.0, 0.0};
              for (int df = 0; df < ndf_w2; ++df)
                for (int i = 0; i < 3; ++i) u_q[i] = u_q[i] + u(map_w2(cell, df) + k) * basis_w2(i, df, p);
              uv_at_quad[0] = u_q[0];
              uv_at_quad[1] = u_q[1];
              w_at_quad[2] = u_q[2];
              r_def juv[3], jw[3];
              matvec3(jac, uv_at_quad, juv);
              matvec3(jac, w_at_quad, jw);
              const r_def dot_uv = juv[0] * juv[0] + juv[1] * juv[1] + juv[2] * juv[2];
              const r_def dot_w = jw[0] * jw[0] + jw[1] * jw[1] + jw[2] * jw[2];
              const r_def ke_uv_term = 0.5 * dot_uv / (dj * dj);
              const r_def ke_w_term = 0.5 * dot_w / (dj * dj);
              const r_def weight = wh(qp1) * wv(qp2) * rho_q * dj;
              kuv = kuv + weight * ke_uv_term;
              kw = kw + weight * ke_w_term;
              kp = kp + weight * phi_q;
              ki = ki + weight * temperature_term;
              km = km + weight * moisture_term;
              // compute_entropy_code
              const r_def e_phys_term = rho_q * Kokkos::log(theta_q);
              const r_def e_dyn_term = 0.5 * rho_q * theta_q * theta_q;
              ep = ep + weight * e_phys_term;
              ed = ed + weight * e_dyn_term;
              // compute_total_aam_code
              r_def x1 = 0.0, x2 = 0.0, x3 = 0.0;
              for (int df = 0; df < g.ndf_chi; ++df) {
                x1 = x1 + chi1_e[df] * basis_chi(0, df, p);
                x2 = x2 + chi2_e[df] * basis_chi(0, df, p);
                x3 = x3 + chi3_e[df] * basis_chi(0, df, p);
              }
              r_def x_vec[3], lon, lat, r;
              coords::alphabetar2xyz(x1, x2, x3 + radius, ipanel, x_vec[0], x_vec[1], x_vec[2]);
              {
                r_def gx, gy, gz;
                coords::alphabetar2xyz(x1, x2, x3 + radius, ipanel, gx, gy, gz);
                idealised::xyz2llr(gx, gy, gz, lon, lat, r);
              }
              const r_def z_hat[3] = {0.0, 0.0, 1.0};
              r_def r_vec[3], z_hat_s[3];
              cart2sphere_vector(x_vec, x_vec, r_vec);
              cart2sphere_vector(x_vec, z_hat, z_hat_s);
              const r_def omega_vec[3] = {0.0, omega * Kokkos::cos(lat), omega * Kokkos::sin(lat)};
              r_def j_u[3], s_ju[3], om_r[3], u_vec[3], am[3];
              matvec3(jac, u_q, j_u);
              cart2sphere_vector(x_vec, j_u, s_ju);
              cross_product(omega_vec, r_vec, om_r);
              for (int i = 0; i < 3; ++i) u_vec[i] = s_ju[i] + om_r[i] * dj;
              cross_product(r_vec, u_vec, am);
              const r_def dot_am = z_hat_s[0] * am[0] + z_hat_s[1] * am[1] + z_hat_s[2] * am[2];
              am_sum = am_sum + wh(qp1) * wv(qp2) * rho_q * dot_am;
            }
          ke_uv(i3) = kuv;
          ke_w(i3) = kw;
          pot(i3) = kp;
          inte(i3) = ki;
          moist(i3) = km;
          e_phys(i3) = ep;
          e_dyn(i3) = ed;
          aam(i3) = am_sum;
        }
      });
  for (Field& f : out) f.set_dirty();
  r_def total[8];
  for (int i = 0; i < 8; ++i) total[i] = sum_x(out[i]);
  const r_def total_energy = total[0] + total[1] + total[2] + total[3];
  const auto line = [](const std::string& what, const r_def v) {
    log_event("Conservation: " + what + " " + fortran_e(v, 32, 24));
  };
  line("dry mass", total_mass);
  line("total energy", total_energy);
  line("horizontal kinetic energy", total[0]);
  line("vertical kinetic energy", total[1]);
  line("potential energy", total[2]);
  line("dry internal energy", total[3]);
  line("moist internal energy", total[4]);
  line("dry aam", total[7]);
  line("dry physical entropy", total[5]);
  line("dry dynamic entropy", total[6]);
}

}  // namespace gungho_model
