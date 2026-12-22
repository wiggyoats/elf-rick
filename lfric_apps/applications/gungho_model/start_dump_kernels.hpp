// Kernels of the start-dump initialisation (start_dump.cpp): ports of compute_vert_coriolis_matrix_kernel_mod and
// hydrostatic_coriolis_kernel_mod (gungho core_dynamics and initialisation), the two the hydrostatic balance of
// map_fd_to_prognostics needs beyond the ones the analytic start already ports.
#pragma once

#include <Kokkos_Core.hpp>

#include "infrastructure/constants.hpp"
#include "support/device_libm.hpp"
#include "infrastructure/kernel.hpp"
#include "components/science/coordinates.hpp"
#include "science/gungho/dynamics_kernels.hpp"
#include "components/science/fem_kernels.hpp"
#include "components/science/kernels.hpp"

namespace gungho_model::dumpk {

using lfric::r_def;
namespace psy = lfric::psy;
using psy::ANY_DISCONTINUOUS_SPACE;
using psy::ANY_SPACE;
using psy::CELL_COLUMN;
using psy::GH_INTEGER;
using psy::GH_READ;
using psy::GH_READWRITE;
using psy::GH_REAL;
using psy::GH_WRITE;
using psy::W2;
using psy::W3;
using psy::Wtheta;
using psy::field;
using psy::scalar;

// compute_vert_coriolis_matrix_kernel: the operator W2 -> Wtheta that takes the vertical component of 2 Omega x u
// (the vertical Coriolis term, k . (2 Omega x J u_hat), without the 1/detJ that cancels).
struct compute_vert_coriolis_matrix_kernel {
  static constexpr const char* name = "compute_vert_coriolis_matrix";
  static constexpr auto meta_args =
      psy::args(psy::operator_(GH_REAL, GH_WRITE, Wtheta, W2),                         // matrix
                psy::field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(9)),                  // chi
                field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),                   // panel_id
                scalar(GH_REAL, GH_READ),                                              // omega
                scalar(GH_REAL, GH_READ));                                             // f_lat
  static constexpr auto meta_funcs = psy::funcs(psy::func(Wtheta, psy::GH_BASIS), psy::func(W2, psy::GH_BASIS),
                                                psy::func(ANY_SPACE(9), psy::GH_BASIS, psy::GH_DIFF_BASIS));
  static constexpr auto gh_shape = psy::GH_QUADRATURE_XYoZ;
  static constexpr auto operates_on = CELL_COLUMN;
  lfric::coords::ChiTransform transform;
  bool planar = false;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out_operator<>& matrix,
                               const psy::in_vector<3>& chi, const psy::in<>& panel_id, const r_def omega,
                               const r_def f_lat, const psy::Basis& basis_wt, const psy::Basis& basis_w2,
                               const psy::Basis& basis_chi, const psy::Basis& diff_basis_chi,
                               const psy::Quadrature& qr) const {
    const int ndf_wt = matrix.ndf_to(), ndf_w2 = matrix.ndf_from(), ndf_chi = chi.ndf(), nqp_h = qr.nqp_h,
              nqp_v = qr.nqp_v;
    const int ipanel = static_cast<int>(panel_id(0, 0));
    r_def chi1_e[lfric::kernels::max_ndf_chi], chi2_e[lfric::kernels::max_ndf_chi], chi3_e[lfric::kernels::max_ndf_chi];
    for (int k = 0; k < col.nlayers; ++k) {
      for (int df = 0; df < ndf_chi; ++df) {
        chi1_e[df] = chi(0, df, k);
        chi2_e[df] = chi(1, df, k);
        chi3_e[df] = chi(2, df, k);
      }
      for (int i = 0; i < ndf_wt; ++i)
        for (int j = 0; j < ndf_w2; ++j) matrix(k, i, j) = 0.0;
      for (int qp2 = 0; qp2 < nqp_v; ++qp2)
        for (int qp1 = 0; qp1 < nqp_h; ++qp1) {
          const int p = qp1 + qp2 * nqp_h;
          r_def rotation_vector[3], vert_vec[3];
          if (planar) {
            // rotation_vector_fplane
            rotation_vector[0] = 0.0;
            rotation_vector[1] = 2.0 * omega * lfric::dlibm::cos(f_lat);
            rotation_vector[2] = 2.0 * omega * lfric::dlibm::sin(f_lat);
            vert_vec[0] = 0.0;
            vert_vec[1] = 0.0;
            vert_vec[2] = 1.0;
          } else {
            // rotation_vector_sphere and vert_vector_sphere
            r_def c[3] = {0.0, 0.0, 0.0};
            for (int df = 0; df < ndf_chi; ++df) {
              c[0] = c[0] + chi1_e[df] * basis_chi(0, df, p);
              c[1] = c[1] + chi2_e[df] * basis_chi(0, df, p);
              c[2] = c[2] + chi3_e[df] * basis_chi(0, df, p);
            }
            r_def lon, lat, r;
            lfric::kernels::chi2llr(transform, c[0], c[1], c[2], ipanel, lon, lat, r);
            const r_def local[3] = {0.0, 2.0 * omega * lfric::dlibm::cos(lat), 2.0 * omega * lfric::dlibm::sin(lat)};
            lfric::kernels::sphere2cart_vector(local, lon, lat, rotation_vector);
            const r_def up[3] = {0.0, 0.0, 1.0};
            lfric::kernels::sphere2cart_vector(up, lon, lat, vert_vec);
          }
          r_def jac[3][3], dj;
          lfric::coords::quadrature_coordinate_jacobian(transform, ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, basis_chi,
                                                        diff_basis_chi, p, jac, dj);
          for (int df_w2 = 0; df_w2 < ndf_w2; ++df_w2) {
            r_def jac_u[3];
            for (int i = 0; i < 3; ++i) {
              r_def s = 0.0;
              for (int j = 0; j < 3; ++j) s = lfric::coords::matmul_step(s, jac[i][j], basis_w2(j, df_w2, p));
              jac_u[i] = s;
            }
            const r_def cross[3] = {rotation_vector[1] * jac_u[2] - rotation_vector[2] * jac_u[1],
                                    rotation_vector[2] * jac_u[0] - rotation_vector[0] * jac_u[2],
                                    rotation_vector[0] * jac_u[1] - rotation_vector[1] * jac_u[0]};
            r_def dot = 0.0;
            for (int i = 0; i < 3; ++i) dot = dot + vert_vec[i] * cross[i];
            const r_def k_dot_omega_cross_u = qr.wqp_h(qp1) * qr.wqp_v(qp2) * dot;
            for (int df_wt = 0; df_wt < ndf_wt; ++df_wt)
              matrix(k, df_wt, df_w2) = matrix(k, df_wt, df_w2) - basis_wt(0, df_wt, p) * k_dot_omega_cross_u;
          }
        }
    }
  }
};

// hydrostatic_coriolis_kernel: the Exner pressure of a column from hydrostatic balance (with the vertical Coriolis
// term), downwards and upwards from the level eos_index where the equation of state fixed it. Level numbers as in
// the Fortran: the loops run over the cell below a face (k - 1) and k.
struct hydrostatic_coriolis_kernel {
  static constexpr const char* name = "hydrostatic_coriolis";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_READWRITE, W3),          // exner
                                              field(GH_REAL, GH_READ, Wtheta),           // theta
                                              field(GH_REAL, GH_READ, Wtheta),           // coriolis_term
                                              psy::field_vector<3>(GH_REAL, GH_READ, Wtheta),  // moist_dyn
                                              field(GH_REAL, GH_READ, W3),               // phi
                                              field(GH_REAL, GH_READ, W3),               // height_w3
                                              field(GH_REAL, GH_READ, W3),               // w3_mask
                                              scalar(GH_REAL, GH_READ),                  // cp
                                              scalar(GH_INTEGER, GH_READ));              // eos_index
  static constexpr auto operates_on = CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& exner, const psy::in<>& theta,
                               const psy::in<>& coriolis_term, const psy::in_vector<3>& moist_dyn,
                               const psy::in<>& phi, const psy::in<>& height_w3, const psy::in<>& w3_mask,
                               const r_def cp, const int eos_index) const {
    if (w3_mask(0, 0) < 0.5) return;
    const int nlayers = col.nlayers;
    const int eos_index_m1 = eos_index - 1;
    // moist_dyn_gas = component 0, moist_dyn_tot = 1
    const auto theta_moist = [&](const int k) { return moist_dyn(0, 0, k) * theta(0, k) / moist_dyn(1, 0, k); };
    for (int k = eos_index_m1; k >= 1; --k) {
      const r_def dz = height_w3(0, k) - height_w3(0, k - 1);
      exner(0, k - 1) = exner(0, k) - (coriolis_term(0, k - 1) * dz + (phi(0, k - 1) - phi(0, k))) / (cp * theta_moist(k));
    }
    for (int k = eos_index_m1; k <= nlayers - 2; ++k) {
      const r_def dz = height_w3(0, k + 1) - height_w3(0, k);
      exner(0, k + 1) = exner(0, k) + (coriolis_term(0, k) * dz + (phi(0, k) - phi(0, k + 1))) / (cp * theta_moist(k + 1));
    }
  }
};

// regrav_preserve_t_kernel: the Exner pressure of a column integrated upwards from the first level in hydrostatic balance (with the vertical
// Coriolis term) for a given absolute temperature: the deep atmosphere's start. One where the mask is off.
struct regrav_preserve_t_kernel {
  static constexpr const char* name = "regrav_preserve_t";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_READWRITE, W3),   // exner
                                              field(GH_REAL, GH_READ, Wtheta),    // temperature
                                              field(GH_REAL, GH_READ, Wtheta),    // coriolis_term
                                              field(GH_REAL, GH_READ, Wtheta),    // moist_dyn_gas
                                              field(GH_REAL, GH_READ, Wtheta),    // moist_dyn_tot
                                              field(GH_REAL, GH_READ, W3),        // phi
                                              field(GH_REAL, GH_READ, W3),        // height_w3
                                              field(GH_REAL, GH_READ, Wtheta),    // height_wth
                                              field(GH_REAL, GH_READ, W3),        // mask_w3
                                              scalar(GH_REAL, GH_READ));          // cp
  static constexpr auto operates_on = CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& exner, const psy::in<>& temperature,
                               const psy::in<>& coriolis_term, const psy::in<>& moist_dyn_gas, const psy::in<>& moist_dyn_tot,
                               const psy::in<>& phi, const psy::in<>& height_w3, const psy::in<>& height_wth, const psy::in<>& mask_w3,
                               const r_def cp) const {
    if (mask_w3(0, 0) < 0.5) {
      for (int k = 0; k < col.nlayers; ++k) exner(0, k) = 1.0;
      return;
    }
    for (int k = 1; k < col.nlayers; ++k) {
      const r_def temp_virtual = moist_dyn_gas(0, k) * temperature(0, k) / moist_dyn_tot(0, k);
      const r_def dz = height_w3(0, k) - height_w3(0, k - 1);
      const r_def weight1 = (height_w3(0, k) - height_wth(0, k)) / dz;
      const r_def weight2 = (height_wth(0, k) - height_w3(0, k - 1)) / dz;
      exner(0, k) = exner(0, k - 1) * (cp * temp_virtual - (phi(0, k) - phi(0, k - 1) - coriolis_term(0, k) * dz) * weight1) /
                    (cp * temp_virtual + (phi(0, k) - phi(0, k - 1) - coriolis_term(0, k) * dz) * weight2);
    }
  }
};

// regrav_geopot_kernel: the temperature of a column taken as given at geopotential heights, interpolated to the model's own (the heights
// that have those geopotentials under constant gravity). `temp` is a copy of the temperature.
struct regrav_geopot_kernel {
  static constexpr const char* name = "regrav_geopot";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_READWRITE, Wtheta),  // temperature
                                              field(GH_REAL, GH_READ, Wtheta),       // temp
                                              field(GH_REAL, GH_READ, Wtheta),       // height_wth
                                              scalar(GH_REAL, GH_READ));             // planet_radius
  static constexpr auto operates_on = CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& temperature, const psy::in<>& temp,
                               const psy::in<>& height_wth, const r_def planet_radius) const {
    const int top = col.nlayers;
    const auto height_phys = [&](const int k) { return height_wth(0, k) / (1.0 - height_wth(0, k) / planet_radius); };
    for (int kout = 0; kout <= top; ++kout) {
      const r_def z = height_wth(0, kout);
      if (z <= height_phys(0)) {
        temperature(0, kout) = temp(0, 0);
      } else if (z >= height_phys(top)) {
        temperature(0, kout) = temp(0, top);
      } else {
        for (int kin = 0; kin < top; ++kin) {
          if (height_phys(kin + 1) > z) {
            const r_def xi = (z - height_phys(kin)) / (height_phys(kin + 1) - height_phys(kin));
            temperature(0, kout) = (1.0 - xi) * temp(0, kin) + xi * temp(0, kin + 1);
            break;
          }
        }
      }
    }
  }
};

}  // namespace gungho_model::dumpk
