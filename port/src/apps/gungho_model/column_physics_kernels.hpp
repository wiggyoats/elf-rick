// Kernels of the external-forcing algorithms in column_physics.cpp (horiz_mean_alg,
// vertadvect_forcing_alg): each a functor carrying the Fortran kernel's metadata, with an
// operator() for one column, run by psy::invoke. Ports of the kernels named in each
// comment; see column_physics.cpp for the algorithms that call them. profile_interp_kernel,
// which both files use, is in gungho_model_kernels.hpp.
#pragma once

#include <Kokkos_Core.hpp>

#include "infrastructure/constants.hpp"
#include "infrastructure/kernel.hpp"
#include "science/coordinates.hpp"
#include "science/fem_kernels.hpp"

namespace gungho_model::forcing {

using lfric::r_def;
namespace psy = lfric::psy;
using psy::ANY_DISCONTINUOUS_SPACE;
using psy::ANY_SPACE;
using psy::CELL_COLUMN;
using psy::GH_INC;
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

// extract_2d_field_kernel (gungho external_forcing): one level of a 3D field copied to a 2D field.
struct extract_2d_field_kernel {
  static constexpr const char* name = "extract_2d_field";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),  // twod_field
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(2)),   // field
                                              scalar(GH_INTEGER, GH_READ));                          // extract_layer
  static constexpr auto operates_on = CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column&, const psy::out<>& twod_field, const psy::in<>& field,
                               const int extract_layer) const {
    twod_field(0, 0) = field(0, extract_layer);
  }
};

// set_field_to_profile_kernel (gungho external_forcing): one level of a field set to a value.
struct set_field_to_profile_kernel {
  static constexpr const char* name = "set_field_to_profile";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),  // field
                                              scalar(GH_INTEGER, GH_READ),                           // input_layer
                                              scalar(GH_REAL, GH_READ));                             // layer_value
  static constexpr auto operates_on = CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column&, const psy::out<>& field, const int input_layer,
                               const r_def layer_value) const {
    field(0, input_layer) = layer_value;
  }
};

// vertadvect_kernel (gungho external_forcing): the increment of a Wtheta field by upwind
// advection with a prescribed vertical wind on the W3 levels. The upwind branch writes the
// dof above or the dof below, both in the cell's own column.
struct vertadvect_kernel {
  static constexpr const char* name = "vertadvect";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, Wtheta),  // field_increment
                                              field(GH_REAL, GH_READ, Wtheta),   // field
                                              field(GH_REAL, GH_READ, W3),       // w_rholev
                                              field(GH_REAL, GH_READ, Wtheta),   // height
                                              scalar(GH_REAL, GH_READ));         // dt
  static constexpr auto operates_on = CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& field_increment, const psy::in<>& field,
                               const psy::in<>& w_rholev, const psy::in<>& height, const r_def dt) const {
    for (int k = 0; k < col.nlayers; ++k) {
      field_increment(0, k) = 0.0;
      if (w_rholev(0, k) < 0.0) {
        field_increment(0, k) =
            -(((dt * (field(0, k + 1) - field(0, k))) * w_rholev(0, k)) / (height(0, k + 1) - height(0, k)));
      } else {
        field_increment(0, k + 1) =
            -(((dt * (field(0, k + 1) - field(0, k))) * w_rholev(0, k)) / (height(0, k + 1) - height(0, k)));
      }
    }
    field_increment(0, col.nlayers) = field_increment(0, col.nlayers - 1);
  }
};

// vertadv_wind_kernel (gungho external_forcing): the same for a W3 field, with the vertical
// wind on the Wtheta levels.
struct vertadv_wind_kernel {
  static constexpr const char* name = "vertadv_wind";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_READWRITE, W3),  // field_increment
                                              field(GH_REAL, GH_READ, W3),       // field
                                              field(GH_REAL, GH_READ, Wtheta),   // w_thlev
                                              field(GH_REAL, GH_READ, W3),       // height
                                              scalar(GH_REAL, GH_READ));         // dt
  static constexpr auto operates_on = CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& field_increment, const psy::in<>& field,
                               const psy::in<>& w_thlev, const psy::in<>& height, const r_def dt) const {
    for (int k = 0; k <= col.nlayers - 2; ++k) {
      if (w_thlev(0, k + 1) < 0.0) {
        field_increment(0, k) =
            -(((dt * w_thlev(0, k + 1)) * (field(0, k + 1) - field(0, k))) / (height(0, k + 1) - height(0, k)));
      } else {
        field_increment(0, k + 1) =
            -(((dt * w_thlev(0, k + 1)) * (field(0, k + 1) - field(0, k))) / (height(0, k + 1) - height(0, k)));
      }
    }
    field_increment(0, col.nlayers - 1) = field_increment(0, col.nlayers - 2);
  }
};

// ============================================================================
// Galerkin projections and the wind maps (planar geometry only, as the port)
// ============================================================================

using lfric::kernels::max_ndf_chi;
using lfric::kernels::max_ndf_vector;
using lfric::kernels::max_nqp;

// gp_rhs_kernel: rhs += integral of (field basis . field) * test function * detJ.
// (lfric_core components/science/source/kernel/fem/sci_gp_rhs_kernel_mod.F90)
struct gp_rhs_kernel {
  static constexpr const char* name = "gp_rhs";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_INC, ANY_SPACE(1)),                       // rhs
                                              field(GH_REAL, GH_READ, ANY_SPACE(2)),                      // field
                                              psy::field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(9)),       // chi
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3)));       // panel_id
  static constexpr auto meta_funcs = psy::funcs(psy::func(ANY_SPACE(1), psy::GH_BASIS),
                                                psy::func(ANY_SPACE(2), psy::GH_BASIS),
                                                psy::func(ANY_SPACE(9), psy::GH_BASIS, psy::GH_DIFF_BASIS));
  static constexpr auto gh_shape = psy::GH_QUADRATURE_XYoZ;
  static constexpr auto operates_on = CELL_COLUMN;
  lfric::coords::ChiTransform transform;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& rhs, const psy::in<>& f,
                               const psy::in_vector<3>& chi, const psy::in<>& panel_id, const psy::Basis& basis,
                               const psy::Basis& f_basis, const psy::Basis& basis_chi, const psy::Basis& diff_basis_chi,
                               const psy::Quadrature& qr) const {
    const int ndf = rhs.ndf(), ndf_f = f.ndf(), ndf_chi = chi.ndf(), nqp_h = qr.nqp_h, nqp_v = qr.nqp_v;
    const int ipanel = static_cast<int>(panel_id(0, 0));
    r_def chi1_e[max_ndf_chi], chi2_e[max_ndf_chi], chi3_e[max_ndf_chi];
    r_def dj[max_nqp];
    for (int k = 0; k < col.nlayers; ++k) {
      for (int df = 0; df < ndf_chi; ++df) {
        chi1_e[df] = chi(0, df, k);
        chi2_e[df] = chi(1, df, k);
        chi3_e[df] = chi(2, df, k);
      }
      for (int p = 0; p < nqp_h * nqp_v; ++p) {
        r_def jac[3][3];
        lfric::coords::quadrature_coordinate_jacobian(transform, ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, basis_chi,
                                                      diff_basis_chi, p, jac, dj[p]);
      }
      for (int df = 0; df < ndf; ++df)
        for (int qp2 = 0; qp2 < nqp_v; ++qp2)
          for (int qp1 = 0; qp1 < nqp_h; ++qp1) {
            const int p = qp1 + qp2 * nqp_h;
            r_def rhs_cell = 0.0;
            for (int df2 = 0; df2 < ndf_f; ++df2) rhs_cell = rhs_cell + f_basis(0, df2, p) * f(df2, k);
            rhs(df, k) = rhs(df, k) + qr.wqp_h(qp1) * qr.wqp_v(qp2) * basis(0, df, p) * rhs_cell * dj[p];
          }
    }
  }
};

// gp_vector_rhs_kernel: the three Cartesian components of a W2 field, projected
// the same way (planar, so the Hdiv map J u / detJ gives the physical components).
// (lfric_core components/science/source/kernel/fem/sci_gp_vector_rhs_kernel_mod.F90)
struct gp_vector_rhs_kernel {
  static constexpr const char* name = "gp_vector_rhs";
  static constexpr auto meta_args = psy::args(psy::field_vector<3>(GH_REAL, GH_INC, ANY_SPACE(1)),         // rhs
                                              field(GH_REAL, GH_READ, ANY_SPACE(2)),                      // field
                                              psy::field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(9)),       // chi
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),        // panel_id
                                              field(GH_REAL, GH_READ, W2));                               // w2_field
  static constexpr auto meta_funcs = psy::funcs(psy::func(ANY_SPACE(1), psy::GH_BASIS),
                                                psy::func(ANY_SPACE(2), psy::GH_BASIS),
                                                psy::func(ANY_SPACE(9), psy::GH_BASIS, psy::GH_DIFF_BASIS));
  static constexpr auto gh_shape = psy::GH_QUADRATURE_XYoZ;
  static constexpr auto operates_on = CELL_COLUMN;
  lfric::coords::ChiTransform transform;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout_vector<3>& rhs, const psy::in<>& f,
                               const psy::in_vector<3>& chi, const psy::in<>& panel_id, const psy::in<>& w2_field,
                               const psy::Basis& basis, const psy::Basis& f_basis, const psy::Basis& basis_chi,
                               const psy::Basis& diff_basis_chi, const psy::Quadrature& qr) const {
    const int ndf = rhs.ndf(), ndf_f = f.ndf(), ndf_chi = chi.ndf(), nqp_h = qr.nqp_h, nqp_v = qr.nqp_v;
    const int ipanel = static_cast<int>(panel_id(0, 0));
    r_def chi1_e[max_ndf_chi], chi2_e[max_ndf_chi], chi3_e[max_ndf_chi];
    r_def dj[max_nqp], jac[max_nqp][3][3];
    for (int k = 0; k < col.nlayers; ++k) {
      for (int df = 0; df < ndf_chi; ++df) {
        chi1_e[df] = chi(0, df, k);
        chi2_e[df] = chi(1, df, k);
        chi3_e[df] = chi(2, df, k);
      }
      for (int p = 0; p < nqp_h * nqp_v; ++p)
        lfric::coords::quadrature_coordinate_jacobian(transform, ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, basis_chi,
                                                      diff_basis_chi, p, jac[p], dj[p]);
      for (int df = 0; df < ndf; ++df)
        for (int qp2 = 0; qp2 < nqp_v; ++qp2)
          for (int qp1 = 0; qp1 < nqp_h; ++qp1) {
            const int p = qp1 + qp2 * nqp_h;
            r_def u_at_quad[3] = {0.0, 0.0, 0.0};
            for (int df2 = 0; df2 < ndf_f; ++df2) {
              const r_def x = f(df2, k);
              for (int i = 0; i < 3; ++i) u_at_quad[i] = u_at_quad[i] + f_basis(i, df2, p) * x;
            }
            // Hdiv: MATMUL(jacobian, u) / dj
            r_def u_physical[3];
            for (int i = 0; i < 3; ++i) {
              r_def sum = 0.0;
              for (int j = 0; j < 3; ++j) sum = lfric::coords::matmul_step(sum, jac[p][i][j], u_at_quad[j]);
              u_physical[i] = sum / dj[p];
            }
            const r_def integrand = qr.wqp_h(qp1) * qr.wqp_v(qp2) * basis(0, df, p) * dj[p];
            rhs(0, df, k) = rhs(0, df, k) + integrand * u_physical[0];
            rhs(1, df, k) = rhs(1, df, k) + integrand * u_physical[1];
            rhs(2, df, k) = rhs(2, df, k) + integrand * u_physical[2];
          }
    }
    (void)w2_field;
  }
};

// compute_map_u_operators_kernel: the W2 x W3 operators that take the x and y
// components at cell centres, and the W2 x Wtheta one that takes the vertical
// component, to the right-hand side of a W2 projection (planar geometry).
// (lfric_core components/science/source/kernel/inter_function_space/sci_compute_map_u_operators_kernel_mod.F90)
struct compute_map_u_operators_kernel {
  static constexpr const char* name = "compute_map_u_operators";
  static constexpr auto meta_args = psy::args(psy::operator_(GH_REAL, GH_WRITE, W2, W3),                  // u_lon_op
                                              psy::operator_(GH_REAL, GH_WRITE, W2, W3),                  // u_lat_op
                                              psy::operator_(GH_REAL, GH_WRITE, W2, Wtheta),              // u_up_op
                                              psy::field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(9)),       // chi
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3)));       // panel_id
  static constexpr auto meta_funcs = psy::funcs(psy::func(W2, psy::GH_BASIS), psy::func(W3, psy::GH_BASIS),
                                                psy::func(Wtheta, psy::GH_BASIS),
                                                psy::func(ANY_SPACE(9), psy::GH_BASIS, psy::GH_DIFF_BASIS));
  static constexpr auto gh_shape = psy::GH_QUADRATURE_XYoZ;
  static constexpr auto operates_on = CELL_COLUMN;
  lfric::coords::ChiTransform transform;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out_operator<>& lon, const psy::out_operator<>& lat,
                               const psy::out_operator<>& up, const psy::in_vector<3>& chi, const psy::in<>& panel_id,
                               const psy::Basis& basis_w2, const psy::Basis& basis_w3, const psy::Basis& basis_wt,
                               const psy::Basis& basis_chi, const psy::Basis& diff_basis_chi,
                               const psy::Quadrature& qr) const {
    const int ndf_w2 = lon.ndf_to(), ndf_w3 = lon.ndf_from(), ndf_wt = up.ndf_from(), ndf_chi = chi.ndf(),
              nqp_h = qr.nqp_h, nqp_v = qr.nqp_v;
    const int ipanel = static_cast<int>(panel_id(0, 0));
    r_def chi1_e[max_ndf_chi], chi2_e[max_ndf_chi], chi3_e[max_ndf_chi];
    const auto matvec = [](const r_def jac[3][3], const r_def v[3], r_def out[3]) {
      for (int i = 0; i < 3; ++i) {
        r_def s = 0.0;
        for (int j = 0; j < 3; ++j) s = lfric::coords::matmul_step(s, jac[i][j], v[j]);
        out[i] = s;
      }
    };
    const auto dot3 = [](const r_def a[3], const r_def b[3]) {
      r_def s = 0.0;
      for (int i = 0; i < 3; ++i) s = s + a[i] * b[i];
      return s;
    };
    for (int k = 0; k < col.nlayers; ++k) {
      for (int i = 0; i < ndf_w2; ++i) {
        for (int j = 0; j < ndf_w3; ++j) lon(k, i, j) = lat(k, i, j) = 0.0;
        for (int j = 0; j < ndf_wt; ++j) up(k, i, j) = 0.0;
      }
      for (int df = 0; df < ndf_chi; ++df) {
        chi1_e[df] = chi(0, df, k);
        chi2_e[df] = chi(1, df, k);
        chi3_e[df] = chi(2, df, k);
      }
      for (int qp2 = 0; qp2 < nqp_v; ++qp2)
        for (int qp1 = 0; qp1 < nqp_h; ++qp1) {
          const int p = qp1 + qp2 * nqp_h;
          r_def jac[3][3], dj;
          lfric::coords::quadrature_coordinate_jacobian(transform, ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, basis_chi,
                                                        diff_basis_chi, p, jac, dj);
          for (int df3 = 0; df3 < ndf_w3; ++df3)
            for (int df2 = 0; df2 < ndf_w2; ++df2) {
              const r_def b[3] = {basis_w2(0, df2, p), basis_w2(1, df2, p), basis_w2(2, df2, p)};
              r_def jb[3];
              matvec(jac, b, jb);
              const r_def lon_phys[3] = {basis_w3(0, df3, p), 0.0, 0.0};
              const r_def lat_phys[3] = {0.0, basis_w3(0, df3, p), 0.0};
              lon(k, df2, df3) = lon(k, df2, df3) + qr.wqp_h(qp1) * qr.wqp_v(qp2) * dot3(jb, lon_phys);
              lat(k, df2, df3) = lat(k, df2, df3) + qr.wqp_h(qp1) * qr.wqp_v(qp2) * dot3(jb, lat_phys);
            }
          for (int dft = 0; dft < ndf_wt; ++dft)
            for (int df2 = 0; df2 < ndf_w2; ++df2) {
              const r_def b[3] = {basis_w2(0, df2, p), basis_w2(1, df2, p), basis_w2(2, df2, p)};
              r_def jb[3];
              matvec(jac, b, jb);
              const r_def up_phys[3] = {0.0, 0.0, basis_wt(0, dft, p)};
              up(k, df2, dft) = up(k, df2, dft) + qr.wqp_h(qp1) * qr.wqp_v(qp2) * dot3(jb, up_phys);
            }
        }
    }
  }
};

}  // namespace gungho_model::forcing
