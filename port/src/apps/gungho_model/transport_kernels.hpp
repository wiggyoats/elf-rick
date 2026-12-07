// Kernels of gungho_model's transport (transport.cpp): the geometry
// kernels (directional and upwind det J at W2, the divergence of a flux), the
// monotonic limiter, the sampling of a W3 field at W2 nodes and the conversion
// of a W2 field to Cartesian components, each a functor carrying the Fortran
// kernel's metadata, with an operator() for one column, run by psy::invoke.
// Ports of the kernels named in each comment; see transport.cpp for the
// algorithms that call them.
//
// The kernels the simple_diffusion port already needed (calc_detj_at_w2,
// calc_dA_at_w2, multiplicity) are in science/kernels.hpp.
#pragma once

#include <Kokkos_Core.hpp>

#include "infrastructure/constants.hpp"
#include "infrastructure/kernel.hpp"
#include "infrastructure/reference_element.hpp"
#include "science/coordinates.hpp"
#include "science/kernels.hpp"

namespace gungho_model::transport_kernels {

using lfric::r_def;
namespace psy = lfric::psy;
using psy::ANY_DISCONTINUOUS_SPACE;
using psy::ANY_SPACE;
using psy::CELL_COLUMN;
using psy::CROSS;
using psy::GH_EVALUATOR;
using psy::GH_INC;
using psy::GH_INTEGER;
using psy::GH_LOGICAL;
using psy::GH_READ;
using psy::GH_READWRITE;
using psy::GH_REAL;
using psy::GH_WRITE;
using psy::STENCIL;
using psy::W2;
using psy::W3;
using psy::Wtheta;
using psy::field;
using psy::field_vector;
using psy::scalar;

// LFRic's reference-element numbering of a lowest-order W2 cell, zero-based.
enum { W = 0, S = 1, E = 2, N = 3, B = 4, T = 5 };

// calc_directional_detj_at_w2_kernel: det J at the bottom (direction 1) or
// top (direction 0) node of each cell, written at the interior vertical
// faces, so that the face holds the value of the cell above (direction 1) or
// below (direction 0) it. `transform` stands in for the kernel's geometry,
// topology, coord_system and scaled_radius scalars, and `direction` the scalar
// of that name (a scalar argument beside meta_funcs does not compile in invoke:
// space_named calls .fs() on every argument).
struct calc_directional_detj_at_w2_kernel {
  static constexpr const char* name = "calc_directional_detj_at_w2";
  static constexpr auto meta_args =
      psy::args(field(GH_REAL, GH_INC, W2),                                   // detj_w2
                field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(1)),              // chi
                field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3)));         // panel_id
  static constexpr auto meta_funcs = psy::funcs(psy::func(ANY_SPACE(1), psy::GH_BASIS, psy::GH_DIFF_BASIS));
  static constexpr auto gh_shape = GH_EVALUATOR;
  static constexpr auto operates_on = CELL_COLUMN;
  lfric::coords::ChiTransform transform;
  int direction = 1;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& detj_w2, const psy::in_vector<3>& chi,
                               const psy::in<>& panel_id, const psy::Basis& basis_chi,
                               const psy::Basis& diff_basis_chi) const {
    const int ndf_chi = chi.ndf();
    const int ipanel = static_cast<int>(panel_id(0, 0));
    r_def chi1_e[lfric::kernels::max_ndf_chi], chi2_e[lfric::kernels::max_ndf_chi],
        chi3_e[lfric::kernels::max_ndf_chi];
    const int df = 5 - direction;  // bottom dof for "above", top dof for "below"
    const int k_start = direction, k_end = col.nlayers - 2 + direction;
    for (int k = k_start; k <= k_end; ++k) {
      for (int cdf = 0; cdf < ndf_chi; ++cdf) {
        chi1_e[cdf] = chi(0, cdf, k);
        chi2_e[cdf] = chi(1, cdf, k);
        chi3_e[cdf] = chi(2, cdf, k);
      }
      r_def jac[3][3], detj;
      lfric::coords::pointwise_coordinate_jacobian(transform, ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, basis_chi,
                                                   diff_basis_chi, df, jac, detj);
      detj_w2(df, k) = detj;
    }
  }
};

// calc_upwind_detj_at_w2_kernel: on interior vertical faces, det J from the
// cell the wind blows out of.
struct calc_upwind_detj_at_w2_kernel {
  static constexpr const char* name = "calc_upwind_detj_at_w2";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, W2),   // detj_w2
                                              field(GH_REAL, GH_READ, W2),    // detj_w2_above
                                              field(GH_REAL, GH_READ, W2),    // detj_w2_below
                                              field(GH_REAL, GH_READ, W2));   // wind
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& detj_w2, const psy::in<>& above,
                               const psy::in<>& below, const psy::in<>& wind) const {
    for (int k = 1; k <= col.nlayers - 2; ++k) {
      const r_def sign = Kokkos::copysign(1.0, wind(T, k));
      detj_w2(T, k) = 0.5 * (1.0 - sign) * above(T, k) + 0.5 * (1.0 + sign) * below(T, k);
    }
  }
};

// fv_divergence_3d_kernel: the net flux out of each cell over its volume.
struct fv_divergence_3d_kernel {
  static constexpr const char* name = "fv_divergence_3d";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, W3),   // difference
                                              field(GH_REAL, GH_READ, W2),    // flux
                                              field(GH_REAL, GH_READ, W3));   // detj_w3
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& difference, const psy::in<>& flux,
                               const psy::in<>& detj_w3) const {
    for (int k = 0; k < col.nlayers; ++k)
      difference(0, k) = (flux(E, k) - flux(W, k) + flux(S, k) - flux(N, k) + flux(B, k + 1) - flux(B, k)) /
                         detj_w3(0, k);
  }
};

// sample_field_kernel: adds a W3 field, evaluated at each W2 node and
// weighted by the node's reciprocal multiplicity, to the W2 field.
struct sample_field_kernel {
  static constexpr const char* name = "sample_field";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_INC, ANY_SPACE(1)),    // reconstruction
                                              field(GH_REAL, GH_READ, ANY_SPACE(1)),   // rmultiplicity
                                              field(GH_REAL, GH_READ, ANY_SPACE(2)));  // field
  static constexpr auto meta_funcs = psy::funcs(psy::func(ANY_SPACE(2), psy::GH_BASIS));
  static constexpr auto gh_shape = GH_EVALUATOR;
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& f1, const psy::in<>& rmultiplicity,
                               const psy::in<>& f2, const psy::Basis& basis_2) const {
    for (int k = 0; k < col.nlayers; ++k)
      for (int df = 0; df < f1.ndf(); ++df) {
        r_def f_at_node = 0.0;
        for (int d2 = 0; d2 < f2.ndf(); ++d2) f_at_node = f_at_node + f2(d2, k) * basis_2(0, d2, df);
        f1(df, k) = f1(df, k) + f_at_node * rmultiplicity(df, k);
      }
  }
};

// monotonic_update_kernel ('clipping'): limits the advective increment so
// that the update stays within the range of the field's values in the cross
// stencil (do_horizontal) and the levels next to it (do_vertical).
struct monotonic_update_kernel {
  static constexpr const char* name = "monotonic_update";
  static constexpr auto meta_args =
      psy::args(field(GH_REAL, GH_READWRITE, ANY_DISCONTINUOUS_SPACE(1)),                    // adv
                field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(1), STENCIL(CROSS)),         // field
                scalar(GH_REAL, GH_READ),                                                    // dt
                scalar(GH_LOGICAL, GH_READ),                                                 // do_horizontal
                scalar(GH_LOGICAL, GH_READ));                                                // do_vertical
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& adv, const psy::in_stencil<>& field_s,
                               const r_def& dt, const bool& do_horizontal, const bool& do_vertical) const {
    const int nl = (col.nlayers - 1) + (adv.ndf() - 1);
    for (int k = 0; k <= nl; ++k) {
      const r_def field0 = field_s(0, 0, k);
      r_def field_max = field0, field_min = field0;
      if (do_horizontal)
        for (int c = 1; c < field_s.size(); ++c) {
          const r_def v = field_s(c, 0, k);
          field_max = field_max > v ? field_max : v;
          field_min = field_min < v ? field_min : v;
        }
      if (do_vertical) {
        const int pmin = k - 1 > 0 ? k - 1 : 0, pmax = nl < k + 1 ? nl : k + 1;
        for (int p = pmin; p <= pmax; ++p) {
          const r_def v = field_s(0, 0, p);
          field_max = field_max > v ? field_max : v;
          field_min = field_min < v ? field_min : v;
        }
      }
      const r_def a_min = (field0 - field_max) / dt, a_max = (field0 - field_min) / dt;
      const r_def x = adv(0, k) > a_min ? adv(0, k) : a_min;
      adv(0, k) = a_max < x ? a_max : x;
    }
  }
};

// dg_convert_hdiv_native_kernel (with native_jacobian): the Cartesian
// components of a W2 field at cell centres, in native coordinates. `planar`
// is a plane mesh, where the Jacobian is the reference one; `transform`
// stands in for the kernel's geometry, topology, coord_system and
// scaled_radius scalars.
struct dg_convert_hdiv_native_kernel {
  static constexpr const char* name = "dg_convert_hdiv_native";
  static constexpr auto meta_args = psy::args(field_vector<3>(GH_REAL, GH_READWRITE, W3),              // physical
                                              field(GH_REAL, GH_READ, W2),                             // hdiv
                                              field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(9)),         // chi
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3)));    // panel_id
  static constexpr auto meta_funcs = psy::funcs(psy::func(W2, psy::GH_BASIS),
                                                psy::func(ANY_SPACE(9), psy::GH_BASIS, psy::GH_DIFF_BASIS));
  static constexpr auto gh_shape = GH_EVALUATOR;
  static constexpr auto operates_on = CELL_COLUMN;
  lfric::coords::ChiTransform transform;
  bool planar = false;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::ColumnFieldVector<r_def, 3>& physical,
                               const psy::in<>& hdiv, const psy::in_vector<3>& chi, const psy::in<>& panel_id,
                               const psy::Basis& basis_w2, const psy::Basis& basis_chi,
                               const psy::Basis& diff_basis_chi) const {
    namespace coords = lfric::coords;
    const int ndf_chi = chi.ndf(), ndf_w2 = hdiv.ndf();
    const int ipanel = static_cast<int>(panel_id(0, 0));
    for (int k = 0; k < col.nlayers; ++k) {
      // native_jacobian: alpha and beta are read from the bottom layer.
      r_def ref[3][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
      for (int dir = 0; dir < 3; ++dir)
        for (int df = 0; df < ndf_chi; ++df) {
          ref[0][dir] = ref[0][dir] + chi(0, df, 0) * diff_basis_chi(dir, df, 0);
          ref[1][dir] = ref[1][dir] + chi(1, df, 0) * diff_basis_chi(dir, df, 0);
          ref[2][dir] = ref[2][dir] + chi(2, df, k) * diff_basis_chi(dir, df, 0);
        }
      r_def alpha = 0.0, beta = 0.0, height = 0.0;
      for (int df = 0; df < ndf_chi; ++df) {
        alpha = alpha + chi(0, df, 0) * basis_chi(0, df, 0);
        beta = beta + chi(1, df, 0) * basis_chi(0, df, 0);
        height = height + chi(2, df, k) * basis_chi(0, df, 0);
      }
      // jacobian_abr2XYZ as written in sci_native_jacobian_mod.
      const r_def r = height + transform.scaled_radius;
      const r_def ta = Kokkos::tan(alpha), tb = Kokkos::tan(beta);
      const r_def panel_rho = psy::sqrt(1.0 + ta * ta + tb * tb);
      const r_def inv_prho3 = 1.0 / (panel_rho * panel_rho * panel_rho);
      r_def abr[3][3];
      abr[0][0] = -r * ta * (1.0 + ta * ta) * inv_prho3;
      abr[1][0] = r * (1.0 + tb * tb) * (1.0 + ta * ta) * inv_prho3;
      abr[2][0] = -r * ta * tb * (1.0 + ta * ta) * inv_prho3;
      abr[0][1] = -r * tb * (1.0 + tb * tb) * inv_prho3;
      abr[1][1] = -r * ta * tb * (1.0 + tb * tb) * inv_prho3;
      abr[2][1] = r * (1.0 + ta * ta) * (1.0 + tb * tb) * inv_prho3;
      abr[0][2] = 1.0 / panel_rho;
      abr[1][2] = ta / panel_rho;
      abr[2][2] = tb / panel_rho;
      r_def sph[3][3], jac[3][3];
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
          r_def s = 0.0;
          for (int l = 0; l < 3; ++l) s = s + coords::panel_rot(i, l, ipanel) * abr[l][j];
          sph[i][j] = s;
        }
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
          r_def s = 0.0;
          for (int l = 0; l < 3; ++l) s = s + sph[i][l] * ref[l][j];
          jac[i][j] = planar ? ref[i][j] : s;
        }
      const r_def dj = jac[0][0] * (jac[1][1] * jac[2][2] - jac[1][2] * jac[2][1]) -
                       jac[0][1] * (jac[1][0] * jac[2][2] - jac[1][2] * jac[2][0]) +
                       jac[0][2] * (jac[1][0] * jac[2][1] - jac[1][1] * jac[2][0]);

      r_def vector_in[3] = {0.0, 0.0, 0.0};
      for (int df = 0; df < ndf_w2; ++df)
        for (int i = 0; i < 3; ++i) vector_in[i] = vector_in[i] + hdiv(df, k) * basis_w2(i, df, 0);
      for (int i = 0; i < 3; ++i) {
        r_def s = 0.0;
        for (int j = 0; j < 3; ++j) s = s + jac[i][j] * vector_in[j];
        physical(i, 0, k) = s / dj;
      }
    }
  }
};

}  // namespace gungho_model::transport_kernels
