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
#include "science/fem_kernels.hpp"
#include "science/gfortran_matmul.hpp"
#include "science/kernels.hpp"

namespace gungho_model::transport_kernels {

using lfric::r_def;
namespace psy = lfric::psy;
using psy::ANY_DISCONTINUOUS_SPACE;
using psy::ANY_W2;
using psy::ANY_SPACE;
using psy::CELL_COLUMN;
using psy::HALO_CELL_COLUMN;
using psy::CROSS;
using psy::CROSS2D;
using psy::REGION;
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
using psy::W2H;
using psy::W2V;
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
// topology, coord_system and scaled_radius scalars.
struct calc_directional_detj_at_w2_kernel {
  static constexpr const char* name = "calc_directional_detj_at_w2";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args =
      psy::args(field(GH_REAL, GH_INC, W2),                                   // detj_w2
                field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(1)),              // chi
                field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),          // panel_id
                psy::scalar(psy::GH_INTEGER, GH_READ));                       // direction
  static constexpr auto meta_funcs = psy::funcs(psy::func(ANY_SPACE(1), psy::GH_BASIS, psy::GH_DIFF_BASIS));
  static constexpr auto gh_shape = GH_EVALUATOR;
  static constexpr auto operates_on = CELL_COLUMN;
  lfric::coords::ChiTransform transform;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& detj_w2, const psy::in_vector<3>& chi,
                               const psy::in<>& panel_id, const int& direction, const psy::Basis& basis_chi,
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

// sci_extend_chi_field_kernel: the coordinates copied, with every halo cell in another panel than the process's
// first cell (panel_id(1), the whole array's first dof) moved into that panel, continuing it across the edge.
// Owned cells and the halo out to the depth the algorithm gives.
struct extend_chi_field_kernel {
  static constexpr const char* name = "extend_chi_field";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args =
      psy::args(field_vector<3>(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(5)),  // alpha_ext, beta_ext, radius_ext
                field_vector<3>(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(5)),   // chi
                field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3)));            // panel_id
  static constexpr auto operates_on = psy::OWNED_AND_HALO_CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out_vector<3>& ext, const psy::in_vector<3>& chi,
                               const psy::in<>& panel_id) const {
    const int ndf = chi.ndf(), nlayers = col.nlayers;
    for (int df = 0; df < ndf; ++df)
      for (int k = 0; k < nlayers; ++k)
        for (int i = 0; i < 3; ++i) ext(i, df, k) = chi(i, df, k);
    const int owned_panel = static_cast<int>(panel_id.dof(0));
    const int halo_panel = static_cast<int>(panel_id(0, 0));
    if (halo_panel == owned_panel) return;
    constexpr int n = lfric::kernels::max_ndf_chi;
    r_def alpha_halo[n], beta_halo[n], alpha_owned[n], beta_owned[n];
    for (int df = 0; df < ndf; ++df) {
      alpha_halo[df] = ext(0, df, 0);
      beta_halo[df] = ext(1, df, 0);
      r_def x, y, z, h_dummy;
      lfric::coords::alphabetar2xyz(alpha_halo[df], beta_halo[df], 1.0, halo_panel, x, y, z);
      lfric::coords::xyz2alphabetar(x, y, z, owned_panel, alpha_owned[df], beta_owned[df], h_dummy);
    }
    const r_def *alpha_e = nullptr, *beta_e = nullptr;
    switch (10 * owned_panel + halo_panel) {
      case 12: case 21: case 36: case 45: case 54: case 63: alpha_e = alpha_owned; beta_e = beta_halo; break;
      case 15: case 26: case 34: case 43: case 51: case 62: alpha_e = alpha_halo; beta_e = beta_owned; break;
      case 14: case 23: case 35: case 46: case 52: case 61: beta_e = alpha_halo; alpha_e = alpha_owned; break;
      case 16: case 25: case 32: case 41: case 53: case 64: alpha_e = beta_halo; beta_e = beta_owned; break;
      default: Kokkos::abort("extend_chi_field: invalid panel edge");
    }
    for (int df = 0; df < ndf; ++df)
      for (int k = 0; k < nlayers; ++k) {
        ext(0, df, k) = alpha_e[df];
        ext(1, df, k) = beta_e[df];
      }
  }
};

// sci_calc_detj_at_w3_kernel: det J at the W3 node of each cell, on the owned cells and the halo cells out to the
// depth the algorithm gives (for the extended-mesh coordinates, whose halo values are not the neighbours' ones).
// `transform` stands in for the kernel's geometry, topology, coord_system and scaled_radius scalars.
struct calc_detj_at_w3_kernel {
  static constexpr const char* name = "calc_detj_at_w3";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args =
      psy::args(field(GH_REAL, GH_WRITE, W3),                                 // detj_w3
                field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(1)),              // chi
                field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3)));         // panel_id
  static constexpr auto meta_funcs = psy::funcs(psy::func(ANY_SPACE(1), psy::GH_BASIS, psy::GH_DIFF_BASIS));
  static constexpr auto gh_shape = GH_EVALUATOR;
  static constexpr auto operates_on = psy::OWNED_AND_HALO_CELL_COLUMN;
  lfric::coords::ChiTransform transform;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& detj_w3, const psy::in_vector<3>& chi,
                               const psy::in<>& panel_id, const psy::Basis& basis_chi,
                               const psy::Basis& diff_basis_chi) const {
    const int ndf_chi = chi.ndf();
    const int ipanel = static_cast<int>(panel_id(0, 0));
    r_def chi1_e[lfric::kernels::max_ndf_chi], chi2_e[lfric::kernels::max_ndf_chi],
        chi3_e[lfric::kernels::max_ndf_chi];
    for (int k = 0; k < col.nlayers; ++k) {
      for (int cdf = 0; cdf < ndf_chi; ++cdf) {
        chi1_e[cdf] = chi(0, cdf, k);
        chi2_e[cdf] = chi(1, cdf, k);
        chi3_e[cdf] = chi(2, cdf, k);
      }
      r_def jac[3][3], detj;
      lfric::coords::pointwise_coordinate_jacobian(transform, ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, basis_chi,
                                                   diff_basis_chi, 0, jac, detj);
      detj_w3(0, k) = detj;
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
      const r_def sign = psy::copysign(1.0, wind(T, k));
      detj_w2(T, k) = 0.5 * (1.0 - sign) * above(T, k) + 0.5 * (1.0 + sign) * below(T, k);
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

// native_jacobian (sci_native_jacobian_mod) at evaluation point `node` of layer k: the Jacobian of the map from the
// reference cell to Cartesian space, and its determinant, for native coordinates (alpha and beta read from the
// bottom layer, as the Fortran does). On a plane (`planar`) it is the reference Jacobian.
LFRIC_KERNEL void native_jacobian(const lfric::coords::ChiTransform& transform, const bool planar,
                                  const psy::in_vector<3>& chi, const int ipanel, const psy::Basis& basis_chi,
                                  const psy::Basis& diff_basis_chi, const int node, const int k, r_def jac[3][3],
                                  r_def& dj) {
  namespace coords = lfric::coords;
  const int ndf_chi = chi.ndf();
  r_def ref[3][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
  for (int dir = 0; dir < 3; ++dir)
    for (int df = 0; df < ndf_chi; ++df) {
      ref[0][dir] = ref[0][dir] + chi(0, df, 0) * diff_basis_chi(dir, df, node);
      ref[1][dir] = ref[1][dir] + chi(1, df, 0) * diff_basis_chi(dir, df, node);
      ref[2][dir] = ref[2][dir] + chi(2, df, k) * diff_basis_chi(dir, df, node);
    }
  r_def alpha = 0.0, beta = 0.0, height = 0.0;
  for (int df = 0; df < ndf_chi; ++df) {
    alpha = alpha + chi(0, df, 0) * basis_chi(0, df, node);
    beta = beta + chi(1, df, 0) * basis_chi(0, df, node);
    height = height + chi(2, df, k) * basis_chi(0, df, node);
  }
  if (transform.lonlat && !planar) {
    // a limited area on the sphere: jacobian_llr2XYZ as written in sci_native_jacobian_mod, then the rotation
    const r_def r = height + transform.scaled_radius;
    const r_def sin_lat = psy::sin(beta), sin_lon = psy::sin(alpha), cos_lat = psy::cos(beta),
                cos_lon = psy::cos(alpha);
    r_def llr[3][3];
    llr[0][0] = -r * sin_lon * cos_lat;
    llr[1][0] = r * cos_lon * cos_lat;
    llr[2][0] = 0.0;
    llr[0][1] = -r * cos_lon * sin_lat;
    llr[1][1] = -r * sin_lon * sin_lat;
    llr[2][1] = r * cos_lat;
    llr[0][2] = cos_lon * cos_lat;
    llr[1][2] = sin_lon * cos_lat;
    llr[2][2] = sin_lat;
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) {
        r_def s = 0.0;
        for (int l = 0; l < 3; ++l) s = s + llr[i][l] * ref[l][j];
        jac[i][j] = s;
      }
    if (transform.to_rotate) {
      r_def unrotated[3][3];
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) unrotated[i][j] = jac[i][j];
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
          r_def s = 0.0;
          for (int l = 0; l < 3; ++l) s = s + transform.rot[i][l] * unrotated[l][j];
          jac[i][j] = s;
        }
    }
    dj = jac[0][0] * (jac[1][1] * jac[2][2] - jac[1][2] * jac[2][1]) -
         jac[0][1] * (jac[1][0] * jac[2][2] - jac[1][2] * jac[2][0]) +
         jac[0][2] * (jac[1][0] * jac[2][1] - jac[1][1] * jac[2][0]);
    return;
  }
  // jacobian_abr2XYZ as written in sci_native_jacobian_mod.
  const r_def r = height + transform.scaled_radius;
  const r_def ta = psy::tan(alpha), tb = psy::tan(beta);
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
  r_def sph[3][3];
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
  dj = jac[0][0] * (jac[1][1] * jac[2][2] - jac[1][2] * jac[2][1]) -
       jac[0][1] * (jac[1][0] * jac[2][2] - jac[1][2] * jac[2][0]) +
       jac[0][2] * (jac[1][0] * jac[2][1] - jac[1][1] * jac[2][0]);
}

// The Cartesian vector of a W2 field at evaluation point `node` of layer k: J u / det J.
LFRIC_KERNEL void hdiv_to_cartesian(const r_def jac[3][3], const r_def dj, const psy::in<>& hdiv,
                                    const psy::Basis& basis_w2, const int node, const int k, r_def out[3]) {
  r_def vector_in[3] = {0.0, 0.0, 0.0};
  for (int df = 0; df < hdiv.ndf(); ++df)
    for (int i = 0; i < 3; ++i) vector_in[i] = vector_in[i] + hdiv(df, k) * basis_w2(i, df, node);
  for (int i = 0; i < 3; ++i) {
    r_def s = 0.0;
    for (int j = 0; j < 3; ++j) s = s + jac[i][j] * vector_in[j];
    out[i] = s / dj;
  }
}

// dg_convert_hdiv_native_kernel (with native_jacobian): the Cartesian
// components of a W2 field at cell centres, in native coordinates. `planar`
// is a plane mesh, where the Jacobian is the reference one; `transform`
// stands in for the kernel's geometry, topology, coord_system and
// scaled_radius scalars.
struct dg_convert_hdiv_native_kernel {
  static constexpr const char* name = "dg_convert_hdiv_native";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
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
    const int ipanel = static_cast<int>(panel_id(0, 0));
    for (int k = 0; k < col.nlayers; ++k) {
      r_def jac[3][3], dj, out[3];
      native_jacobian(transform, planar, chi, ipanel, basis_chi, diff_basis_chi, 0, k, jac, dj);
      hdiv_to_cartesian(jac, dj, hdiv, basis_w2, 0, k, out);
      for (int i = 0; i < 3; ++i) physical(i, 0, k) = out[i];
    }
  }
};

// sci_convert_hdiv_native_kernel: the Cartesian components of a W2 field at each W2 node, in native coordinates,
// added to physical (GH_INC: a shared face gets the sum over its cells; the algorithm then multiplies by the W2
// rmultiplicity). Members as dg_convert_hdiv_native_kernel's.
struct convert_hdiv_native_kernel {
  static constexpr const char* name = "convert_hdiv_native";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args = psy::args(field_vector<3>(GH_REAL, GH_INC, W2),                    // physical
                                              field(GH_REAL, GH_READ, W2),                             // hdiv
                                              field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(9)),         // chi
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3)));    // panel_id
  static constexpr auto meta_funcs = psy::funcs(psy::func(W2, psy::GH_BASIS),
                                                psy::func(ANY_SPACE(9), psy::GH_BASIS, psy::GH_DIFF_BASIS));
  static constexpr auto gh_shape = GH_EVALUATOR;
  static constexpr auto operates_on = CELL_COLUMN;
  lfric::coords::ChiTransform transform;
  bool planar = false;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout_vector<3>& physical,
                               const psy::in<>& hdiv, const psy::in_vector<3>& chi, const psy::in<>& panel_id,
                               const psy::Basis& basis_w2, const psy::Basis& basis_chi,
                               const psy::Basis& diff_basis_chi) const {
    const int ipanel = static_cast<int>(panel_id(0, 0));
    for (int df_w2 = 0; df_w2 < hdiv.ndf(); ++df_w2)
      for (int k = 0; k < col.nlayers; ++k) {
        r_def jac[3][3], dj, out[3];
        native_jacobian(transform, planar, chi, ipanel, basis_chi, diff_basis_chi, df_w2, k, jac, dj);
        hdiv_to_cartesian(jac, dj, hdiv, basis_w2, df_w2, k, out);
        for (int i = 0; i < 3; ++i) physical(i, df_w2, k) = physical(i, df_w2, k) + out[i];
      }
  }
};

// project_ws_to_w2_operator_kernel: the operator taking Cartesian component
// `direction` of a velocity in W3 to its weak projection on W2.
// (lfric_core components/science/source/kernel/inter_function_space/sci_project_ws_to_w2_operator_kernel_mod.F90)
struct project_ws_to_w2_operator_kernel {
  static constexpr const char* name = "project_ws_to_w2_operator";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args =
      psy::args(psy::operator_(GH_REAL, GH_WRITE, W2, ANY_DISCONTINUOUS_SPACE(1)),  // projection_operator
                field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(9)),                      // chi
                field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),                  // panel_id
                psy::scalar(GH_INTEGER, GH_READ));                                    // direction
  static constexpr auto meta_funcs = psy::funcs(psy::func(W2, psy::GH_BASIS),
                                                psy::func(ANY_DISCONTINUOUS_SPACE(1), psy::GH_BASIS),
                                                psy::func(ANY_SPACE(9), psy::GH_BASIS, psy::GH_DIFF_BASIS));
  static constexpr auto gh_shape = psy::GH_QUADRATURE_XYoZ;
  static constexpr auto operates_on = CELL_COLUMN;
  lfric::coords::ChiTransform transform;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out_operator<>& projection_operator,
                               const psy::in_vector<3>& chi, const psy::in<>& panel_id, const int direction,
                               const psy::Basis& basis_w2, const psy::Basis& basis_ws, const psy::Basis& basis_wx,
                               const psy::Basis& diff_basis_wx, const psy::Quadrature& qr) const {
    const int ndf_w2 = projection_operator.ndf_to(), ndf_ws = projection_operator.ndf_from(), ndf_wx = chi.ndf(),
              nqp_h = qr.nqp_h, nqp_v = qr.nqp_v;
    const int ipanel = static_cast<int>(panel_id(0, 0));
    r_def chi1_e[lfric::kernels::max_ndf_chi], chi2_e[lfric::kernels::max_ndf_chi], chi3_e[lfric::kernels::max_ndf_chi];
    for (int k = 0; k < col.nlayers; ++k) {
      for (int df_x = 0; df_x < ndf_wx; ++df_x) {
        chi1_e[df_x] = chi(0, df_x, k);
        chi2_e[df_x] = chi(1, df_x, k);
        chi3_e[df_x] = chi(2, df_x, k);
      }
      for (int df2 = 0; df2 < ndf_w2; ++df2)
        for (int dfs = 0; dfs < ndf_ws; ++dfs) projection_operator(k, df2, dfs) = 0.0;
      for (int qp_v = 0; qp_v < nqp_v; ++qp_v)
        for (int qp_h = 0; qp_h < nqp_h; ++qp_h) {
          const int p = qp_h + qp_v * nqp_h;
          r_def jac[3][3], detj;
          lfric::coords::pointwise_coordinate_jacobian(transform, ndf_wx, chi1_e, chi2_e, chi3_e, ipanel, basis_wx,
                                                       diff_basis_wx, p, jac, detj);
          for (int dfs = 0; dfs < ndf_ws; ++dfs) {
            r_def a3d[3] = {0.0, 0.0, 0.0};
            a3d[direction] = basis_ws(0, dfs, p);
            for (int df2 = 0; df2 < ndf_w2; ++df2) {
              r_def dot = 0.0;
              for (int i = 0; i < 3; ++i) {
                r_def v = 0.0;
                for (int j = 0; j < 3; ++j) v = lfric::coords::matmul_step(v, jac[i][j], basis_w2(j, df2, p));
                dot = dot + v * a3d[i];
              }
              projection_operator(k, df2, dfs) =
                  projection_operator(k, df2, dfs) + qr.wqp_h(qp_h) * qr.wqp_v(qp_v) * dot;
            }
          }
        }
    }
  }
};

// calc_max_cfl_kernel: per cell, the sum of the largest Courant number in each
// direction (lowest order only): the horizontal one from the W2H field's four
// faces, the vertical one from the W2V field's two.
// (lfric_apps gungho transport/common/calc_max_cfl_kernel_mod.F90)
struct calc_max_cfl_kernel {
  static constexpr const char* name = "calc_max_cfl";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, W3),   // sum_cfl
                                              field(GH_REAL, GH_WRITE, W3),   // sum_horizontal_cfl
                                              field(GH_REAL, GH_READ, W2H),   // horizontal_cfl
                                              field(GH_REAL, GH_READ, W2V));  // vertical_cfl
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& sum_cfl, const psy::out<>& sum_horizontal_cfl,
                               const psy::in<>& horizontal_cfl, const psy::in<>& vertical_cfl) const {
    for (int k = 0; k < col.nlayers; ++k) {
      const r_def a1 = psy::abs(horizontal_cfl(0, k)), a3 = psy::abs(horizontal_cfl(2, k));
      const r_def a2 = psy::abs(horizontal_cfl(1, k)), a4 = psy::abs(horizontal_cfl(3, k));
      const r_def max_cfl_h = (a1 > a3 ? a1 : a3) + (a2 > a4 ? a2 : a4);
      const r_def vb = psy::abs(vertical_cfl(0, k)), vt = psy::abs(vertical_cfl(1, k));
      const r_def max_cfl_v = vb > vt ? vb : vt;
      sum_cfl(0, k) = max_cfl_h + max_cfl_v;
      sum_horizontal_cfl(0, k) = max_cfl_h;
    }
  }
};

// sci_extract_w_kernel: the vertical (fifth, lowest-order) W2 dof at every level.
// The metadata names Wtheta for the output: the algorithm passes a W2V field,
// which has the same dofmap, so it is handed over as a field on Wtheta.
// (lfric_core sci_extract_w_kernel_mod.F90)
struct extract_w_kernel {
  static constexpr const char* name = "extract_w";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, Wtheta),  // velocity_w2v
                                              field(GH_REAL, GH_READ, W2));      // u_physics
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& velocity_w2v, const psy::in<>& u_physics) const {
    for (int k = 0; k <= col.nlayers; ++k) velocity_w2v(0, k) = u_physics(4, k);
  }
};

// rtheta_kernel: r_theta -= the FEM advective term -(theta, div(gamma u)) of a
// Wtheta field theta in a W2 wind u, over the cell.
// (lfric_apps gungho transport/fem/rtheta_kernel_mod.F90)
struct rtheta_kernel {
  static constexpr const char* name = "rtheta";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_READWRITE, Wtheta),  // r_theta
                                              field(GH_REAL, GH_READ, Wtheta),       // theta
                                              field(GH_REAL, GH_READ, W2));          // u
  static constexpr auto meta_funcs = psy::funcs(psy::func(Wtheta, psy::GH_BASIS, psy::GH_DIFF_BASIS),
                                                psy::func(W2, psy::GH_BASIS, psy::GH_DIFF_BASIS));
  static constexpr auto gh_shape = psy::GH_QUADRATURE_XYoZ;
  static constexpr auto operates_on = CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& r_theta, const psy::in<>& theta,
                               const psy::in<>& u, const psy::Basis& wtheta_basis, const psy::Basis& wtheta_diff_basis,
                               const psy::Basis& w2_basis, const psy::Basis& w2_diff_basis,
                               const psy::Quadrature& qr) const {
    const int ndf_wt = theta.ndf(), ndf_w2 = u.ndf(), nqp_h = qr.nqp_h, nqp_v = qr.nqp_v;
    for (int k = 0; k < col.nlayers; ++k) {
      r_def rtheta_e[lfric::kernels::max_ndf_local];
      for (int df = 0; df < ndf_wt; ++df) rtheta_e[df] = 0.0;
      for (int qp2 = 0; qp2 < nqp_v; ++qp2)
        for (int qp1 = 0; qp1 < nqp_h; ++qp1) {
          const int p = qp1 + qp2 * nqp_h;
          r_def uq[3] = {0.0, 0.0, 0.0};
          for (int df = 0; df < ndf_w2; ++df)
            for (int d = 0; d < 3; ++d) uq[d] = uq[d] + u(df, k) * w2_basis(d, df, p);
          r_def div_u = 0.0;
          for (int df = 0; df < ndf_w2; ++df) div_u = div_u + u(df, k) * w2_diff_basis(0, df, p);
          r_def theta_q = 0.0;
          for (int df = 0; df < ndf_wt; ++df) theta_q = theta_q + theta(df, k) * wtheta_basis(0, df, p);
          for (int df = 0; df < ndf_wt; ++df) {
            r_def dot = 0.0;
            for (int d = 0; d < 3; ++d) dot = dot + uq[d] * wtheta_diff_basis(d, df, p);
            rtheta_e[df] = rtheta_e[df] +
                           qr.wqp_h(qp1) * qr.wqp_v(qp2) * theta_q * (wtheta_basis(0, df, p) * div_u + dot);
          }
        }
      for (int df = 0; df < ndf_wt; ++df) r_theta(df, k) = r_theta(df, k) - rtheta_e[df];
    }
  }
};

// rtheta_bd_kernel: the side-face part of the FEM advective term of a Wtheta field: the centred flux of theta u
// through the cell's four side faces, theta and u on a face being taken from the two cells that share it (depth-1
// CROSS stencils). Unlike the solver's boundary kernels it has no test for cells with fewer than four neighbours.
// (lfric_apps gungho transport/fem/rtheta_bd_kernel_mod.F90)
struct rtheta_bd_kernel {
  static constexpr const char* name = "rtheta_bd";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_READWRITE, Wtheta),                  // r_theta_bd
                                              field(GH_REAL, GH_READ, Wtheta, STENCIL(CROSS)),       // theta
                                              field(GH_REAL, GH_READ, W2, STENCIL(CROSS)));          // u
  static constexpr auto meta_funcs = psy::funcs(psy::func(W2, psy::GH_BASIS), psy::func(Wtheta, psy::GH_BASIS));
  static constexpr auto meta_mesh = psy::mesh_properties(psy::ADJACENT_FACE);
  static constexpr auto meta_reference_element = psy::reference_element_properties(
      psy::NORMALS_TO_HORIZONTAL_FACES, psy::OUTWARD_NORMALS_TO_HORIZONTAL_FACES);
  static constexpr auto gh_shape = psy::GH_QUADRATURE_FACE;
  static constexpr auto operates_on = CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& r_theta_bd,
                               const psy::in_stencil<>& theta, const psy::in_stencil<>& u,
                               const psy::FaceBasis& w2_basis_face, const psy::FaceBasis& wtheta_basis_face,
                               const int nfaces_re_h, const psy::ReferenceNormals& normals_to_horizontal_faces,
                               const psy::ReferenceNormals& outward_normals_to_horizontal_faces,
                               const psy::AdjacentFaces& adjacent_face, const psy::FaceQuadrature& qr) const {
    const int ndf_wt = theta.ndf(), ndf_w2 = u.ndf(), nqp_f = qr.nqp_f;
    for (int k = 0; k < col.nlayers; ++k) {
      r_def rtheta_bd_e[lfric::kernels::max_ndf_local];
      for (int df = 0; df < ndf_wt; ++df) rtheta_bd_e[df] = 0.0;
      for (int face = 0; face < nfaces_re_h; ++face) {
        const int face_next = adjacent_face(face);
        // i_face = int(floor(real(mod(face_next, nfaces_re_h)) / 2) + 1) with the Fortran's one-based face_next.
        const int i_face = static_cast<int>(Kokkos::floor(static_cast<r_def>((face_next + 1) % nfaces_re_h) / 2.0) + 1.0);
        const r_def sign_face_next_outward = (i_face % 2 == 1) ? -1.0 : 1.0;  // (-1.0)**i_face
        r_def face_next_inward_normal[3];
        for (int d = 0; d < 3; ++d)
          face_next_inward_normal[d] = -sign_face_next_outward * normals_to_horizontal_faces(d, face_next);
        for (int qp = 0; qp < nqp_f; ++qp) {
          r_def theta_at_uquad = 0.0, theta_next_at_uquad = 0.0;
          for (int df = 0; df < ndf_wt; ++df) {
            theta_at_uquad = theta_at_uquad + theta(0, df, k) * wtheta_basis_face(0, df, qp, face);
            theta_next_at_uquad = theta_next_at_uquad + theta(face + 1, df, k) * wtheta_basis_face(0, df, qp, face_next);
          }
          r_def u_at_uquad[3] = {0.0, 0.0, 0.0}, u_next_at_uquad[3] = {0.0, 0.0, 0.0};
          for (int df = 0; df < ndf_w2; ++df)
            for (int d = 0; d < 3; ++d) {
              u_at_uquad[d] = u_at_uquad[d] + u(0, df, k) * w2_basis_face(d, df, qp, face);
              u_next_at_uquad[d] = u_next_at_uquad[d] + u(face + 1, df, k) * w2_basis_face(d, df, qp, face_next);
            }
          r_def dot_next = 0.0, dot_this = 0.0;
          for (int d = 0; d < 3; ++d) dot_next = dot_next + u_next_at_uquad[d] * face_next_inward_normal[d];
          for (int d = 0; d < 3; ++d)
            dot_this = dot_this + u_at_uquad[d] * outward_normals_to_horizontal_faces(d, face);
          const r_def flux_term = 0.5 * (theta_next_at_uquad * dot_next + theta_at_uquad * dot_this);
          for (int df = 0; df < ndf_wt; ++df) {
            const r_def gamma_wtheta = wtheta_basis_face(0, df, qp, face);
            const r_def bdary_term = gamma_wtheta * flux_term;
            rtheta_bd_e[df] = rtheta_bd_e[df] + qr.wqp_f(qp, face) * bdary_term;
          }
        }
      }
      for (int df = 0; df < ndf_wt; ++df) r_theta_bd(df, k) = r_theta_bd(df, k) + rtheta_bd_e[df];
    }
  }
};

// sci_sort_column_above_kernel: insertion sort of theta in each column, in the
// levels above the first at or above height_to_sort_above.
struct sort_column_above_kernel {
  static constexpr const char* name = "sort_column_above";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_READWRITE, Wtheta),  // theta
                                              field(GH_REAL, GH_READ, Wtheta),       // height_wth
                                              scalar(GH_REAL, GH_READ));             // height_to_sort_above
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& theta, const psy::in<>& height_wth,
                               const r_def height_to_sort_above) const {
    const int nlayers = col.nlayers;
    int k_low = nlayers + 1;
    for (int k = 1; k <= nlayers; ++k)
      if (height_wth(0, k) >= height_to_sort_above) {
        k_low = k + 1;
        break;
      }
    for (int k = k_low; k <= nlayers; ++k) {
      const r_def theta_k = theta(0, k);
      int kcnt = k;
      while (theta(0, kcnt - 1) > theta_k) {
        theta(0, kcnt) = theta(0, kcnt - 1);
        kcnt = kcnt - 1;
        if (kcnt < k_low) break;
      }
      theta(0, kcnt) = theta_k;
    }
  }
};

// ---------------------------------------------------------------------------------------------------------------
// The method-of-lines reconstruction family. The reconstruction is a multidata field (ndata values per W3 or Wtheta
// dof, layer first: the Fortran's map_md(1) + d * nl + k, here recon(0, d * nl + k)); the coefficients are multidata
// fields too (ndata first: map_c(1) + k * ndata + j, here coeff(0, k * ndata + j)). The kernels are ports of the
// Fortran ones of gungho/source/kernel/transport/mol, line for line.
// ---------------------------------------------------------------------------------------------------------------

// poly1d_reconstruction_kernel: the field on each of the four side faces from the cells of a line through the cell
// across that face (a cross stencil of depth order / 2). W3 fields hold nlayers values per column, Wtheta nlayers + 1.
struct poly1d_reconstruction_kernel {
  static constexpr const char* name = "poly1d_reconstruction";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),                 // reconstruction
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(2), STENCIL(CROSS)),  // tracer
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),                  // coeff
                                              scalar(GH_INTEGER, GH_READ));                                          // order
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& reconstruction,
                               const psy::in_stencil<>& tracer, const psy::in<>& coeff, const int& order) const {
    constexpr int nfaces = 4, max_np = 8;
    const int nl = (col.nlayers - 1) + (tracer.ndf() - 1);
    // Compute 1d map from the cross stencil: the first cell is always the centre; for order 2 the faces W, S, E, N
    // take stencil cells (1, 2, 4), (1, 3, 5), (1, 2, 4), (1, 3, 5) (one-based).
    const int stencil_depth = order / 2;
    int map1d[max_np][nfaces];
    for (int face = 1; face <= nfaces; ++face) {
      map1d[0][face - 1] = 1;
      int depth = 1;
      const int face_mod = ((face + 1) % 2) * stencil_depth;
      for (int stencil = 2; stencil <= stencil_depth + 1; ++stencil) {
        map1d[stencil + depth - 2][face - 1] = stencil + face_mod;
        map1d[stencil + depth - 1][face - 1] = stencil + order + face_mod;
        depth = depth + 1;
      }
    }
    for (int f = 1; f <= nfaces; ++f) {
      const int df = (f - 1) * (nl + 1);
      for (int k = 0; k <= nl; ++k) reconstruction(0, df + k) = 0.0;
      for (int p = 1; p <= order + 1; ++p) {
        const int ijp = (p - 1 + (f - 1) * (order + 1));
        const int stencil = map1d[p - 1][f - 1];
        for (int k = 0; k <= nl; ++k)
          reconstruction(0, df + k) = reconstruction(0, df + k) + tracer(stencil - 1, 0, k) * coeff(0, ijp);
      }
    }
  }
};

// poly2d_reconstruction_kernel: the field on each side face from the (2 depth + 1)^2 block of cells around the
// cell (a region stencil; `cells_in_stencil` of the `stencil_size` places are filled).
struct poly2d_reconstruction_kernel {
  static constexpr const char* name = "poly2d_reconstruction";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),                   // reconstruction
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(2), STENCIL(REGION)),  // tracer
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),                    // coeff
                                              scalar(GH_INTEGER, GH_READ));                                            // stencil_size
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& reconstruction,
                               const psy::in_stencil<>& tracer, const psy::in<>& coeff, const int& stencil_size) const {
    constexpr int nfaces = 4;
    const int nl = (col.nlayers - 1) + (tracer.ndf() - 1);
    for (int f = 1; f <= nfaces; ++f) {
      const int id_r = (f - 1) * (nl + 1);
      for (int k = 0; k <= nl; ++k) reconstruction(0, id_r + k) = 0.0;
      for (int p = 1; p <= tracer.size(); ++p) {
        const int id_c = (p - 1 + (f - 1) * stencil_size);
        for (int k = 0; k <= nl; ++k)
          reconstruction(0, id_r + k) = reconstruction(0, id_r + k) + tracer(p - 1, 0, k) * coeff(0, id_c);
      }
    }
  }
};

// polyh_wtheta_koren_kernel: the upwind-biased edge value of a Wtheta field with the Koren limiter, from the cross
// of five columns (centre, W, S, E, N); a constant reconstruction where the stencil is shorter.
struct polyh_wtheta_koren_kernel {
  static constexpr const char* name = "polyh_wtheta_koren";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_READWRITE, ANY_DISCONTINUOUS_SPACE(1)),  // reconstruction
                                              field(GH_REAL, GH_READ, Wtheta, STENCIL(CROSS)));          // tracer
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& reconstruction,
                               const psy::in_stencil<>& tracer) const {
    constexpr int nfaces = 4, default_stencil_size = 5;
    const int nlayers = col.nlayers;
    const r_def small_r_tran = 1.0e-30;
    // point(:, df), one-based: the three stencil cells used for face df
    const int point[nfaces][3] = {{4, 1, 2}, {5, 1, 3}, {2, 1, 4}, {3, 1, 5}};
    if (tracer.size() < default_stencil_size) {
      for (int df = 1; df <= nfaces; ++df)
        for (int k = 0; k <= nlayers; ++k) reconstruction(0, (df - 1) * (nlayers + 1) + k) = tracer(0, 0, k);
    } else {
      for (int df = 1; df <= nfaces; ++df)
        for (int k = 0; k <= nlayers; ++k) {
          const r_def x = tracer(point[df - 1][1] - 1, 0, k) - tracer(point[df - 1][0] - 1, 0, k);
          const r_def y = tracer(point[df - 1][2] - 1, 0, k) - tracer(point[df - 1][1] - 1, 0, k);
          // r = y / x, but modified to avoid division by zero
          const r_def r = y / (psy::fmax(psy::abs(x), small_r_tran) * psy::copysign(1.0, x));
          const r_def r1 = 2.0 * r;
          const r_def r2 = (1.0 + r1) / 3.0;
          // max(0, min(r1, r2, 2)), as gfortran evaluates MIN and MAX
          r_def m = r1;
          if (r2 < m) m = r2;
          if (2.0 < m) m = 2.0;
          const r_def phi = m > 0.0 ? m : 0.0;
          const r_def edge_tracer = tracer(point[df - 1][1] - 1, 0, k) + 0.5 * phi * x;
          reconstruction(0, (df - 1) * (nlayers + 1) + k) = edge_tracer;
        }
    }
  }
};

// Port of koren_support_mod: the Koren limiter's phi(r) (max(0, min(2r, (1 + 2r)/3, 2)), as gfortran evaluates MIN
// and MAX) and interpolate_to_regular_grid, the three values of a nonuniform column interpolated to a regular grid of
// the smallest spacing, clipped to their range.
LFRIC_KERNEL r_def koren_edge(const r_def t_centre, const r_def x, const r_def y) {
  const r_def small_r_tran = 1.0e-30;
  // r = y / x, but modified to avoid division by zero
  const r_def r = y / (psy::fmax(psy::abs(x), small_r_tran) * psy::copysign(1.0, x));
  const r_def r1 = 2.0 * r;
  const r_def r2 = (1.0 + r1) / 3.0;
  r_def m = r1;
  if (r2 < m) m = r2;
  if (2.0 < m) m = 2.0;
  const r_def phi = m > 0.0 ? m : 0.0;
  return t_centre + 0.5 * phi * x;
}

LFRIC_KERNEL void interpolate_to_regular_grid(const r_def tracer1, const r_def tracer2, const r_def tracer3,
                                                     const r_def dz1, const r_def dz2, const r_def dz3, r_def& tracer1i,
                                                     r_def& tracer2i, r_def& tracer3i) {
  const r_def h = psy::min(dz1, psy::min(dz2, dz3));
  const r_def fmin = psy::min(tracer1, psy::min(tracer2, tracer3));
  const r_def fmax = psy::max(tracer1, psy::max(tracer2, tracer3));
  const r_def b1 = dz1 + dz2, b2 = dz2 + dz3, b3 = 2.0 * dz2 + dz1;
  const r_def d1 = b1 * (b1 + b2), d2 = b1 * b2, d3 = (b1 + b2) * b2;
  const r_def c11 = (-3.0 * h + dz2) * (-3.0 * h - dz3) / d1;
  const r_def c12 = (-3.0 * h + b3) * (3.0 * h + dz3) / d2;
  const r_def c13 = (-3.0 * h + b3) * (-3.0 * h + dz2) / d3;
  const r_def c21 = (-h + dz2) * (-h - dz3) / d1;
  const r_def c22 = (-h + b3) * (h + dz3) / d2;
  const r_def c23 = (-h + b3) * (-h + dz2) / d3;
  const r_def c31 = (h + dz2) * (h - dz3) / d1;
  const r_def c32 = (h + b3) * (-h + dz3) / d2;
  const r_def c33 = (h + b3) * (h + dz2) / d3;
  tracer1i = c11 * tracer1 + c12 * tracer2 + c13 * tracer3;
  tracer2i = c21 * tracer1 + c22 * tracer2 + c23 * tracer3;
  tracer3i = c31 * tracer1 + c32 * tracer2 + c33 * tracer3;
  tracer1i = psy::max(fmin, psy::min(tracer1i, fmax));
  tracer2i = psy::max(fmin, psy::min(tracer2i, fmax));
  tracer3i = psy::max(fmin, psy::min(tracer3i, fmax));
}

inline constexpr int koren_max_levels = lfric::max_column_layers;

// polyv_wtheta_koren_kernel: adds w d(tracer)/dz at the interior Wtheta levels, from upwind Koren-limited values at
// the cell centres between them (reversible: the centred, distance-weighted values).
struct polyv_wtheta_koren_kernel {
  static constexpr const char* name = "polyv_wtheta_koren";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_READWRITE, Wtheta),  // advective
                                              field(GH_REAL, GH_READ, W2V),          // wind
                                              field(GH_REAL, GH_READ, Wtheta),       // tracer
                                              field(GH_REAL, GH_READ, Wtheta),       // theta_height
                                              scalar(GH_LOGICAL, GH_READ),           // reversible
                                              scalar(GH_LOGICAL, GH_READ));          // logspace
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& advective, const psy::in<>& wind,
                               const psy::in<>& tracer, const psy::in<>& theta_height, const bool& reversible,
                               const bool& logspace) const {
    const int nlayers = col.nlayers;
    if (nlayers + 3 > koren_max_levels) Kokkos::abort("polyv_wtheta_koren: too many layers");
    const r_def eps_r_tran = 2.220446049250313e-16;
    // One-based as in the Fortran; tracer_1d and dz run from 0 to nlayers + 2.
    r_def wind_1d[koren_max_levels], tracer_edge_t[koren_max_levels], tracer_edge_b[koren_max_levels];
    r_def dtracerdz[koren_max_levels], tracer_1d[koren_max_levels], dz[koren_max_levels], zl[koren_max_levels],
        zm[koren_max_levels];
    for (int k = 0; k <= nlayers; ++k) {
      wind_1d[k + 1] = wind(0, k);
      tracer_1d[k + 1] = tracer(0, k);
      zl[k + 1] = theta_height(0, k);
    }
    for (int k = 1; k <= nlayers; ++k) zm[k] = 0.5 * (zl[k] + zl[k + 1]);
    for (int k = 2; k <= nlayers; ++k) dz[k] = zm[k] - zm[k - 1];
    dz[0] = dz[1] = 2.0 * (zm[1] - zl[1]);
    dz[nlayers + 1] = dz[nlayers + 2] = 2.0 * (zl[nlayers + 1] - zm[nlayers]);
    {
      const r_def t1 = tracer_1d[2] - tracer_1d[1];
      const r_def t2 = tracer_1d[nlayers + 1] - tracer_1d[nlayers];
      tracer_1d[0] = tracer_1d[1] - t1;
      tracer_1d[nlayers + 2] = tracer_1d[nlayers + 1] + t2;
    }
    if (logspace)
      for (int k = 0; k <= nlayers + 2; ++k) tracer_1d[k] = psy::log(psy::fmax(eps_r_tran, psy::abs(tracer_1d[k])));
    if (reversible) {
      for (int k = 1; k <= nlayers; ++k) {
        const r_def t1 = dz[k] + dz[k + 1];
        const r_def t2 = dz[k] / t1;
        const r_def t3 = 1.0 - t2;
        tracer_edge_t[k] = t3 * tracer_1d[k] + t2 * tracer_1d[k + 1];
      }
      if (logspace)
        for (int k = 1; k <= nlayers; ++k) tracer_edge_t[k] = psy::exp(tracer_edge_t[k]);
      for (int k = 2; k <= nlayers; ++k) dtracerdz[k] = tracer_edge_t[k] - tracer_edge_t[k - 1];
    } else {
      for (int k = 1; k <= nlayers + 1; ++k) {
        r_def t1, t2, t3;
        interpolate_to_regular_grid(tracer_1d[k - 1], tracer_1d[k], tracer_1d[k + 1], dz[k - 1], dz[k], dz[k + 1], t1,
                                    t2, t3);
        tracer_edge_t[k] = koren_edge(t2, t2 - t1, t3 - t2);
        tracer_edge_b[k] = koren_edge(t2, t2 - t3, t1 - t2);
      }
      if (logspace)
        for (int k = 1; k <= nlayers + 1; ++k) {
          tracer_edge_t[k] = psy::exp(tracer_edge_t[k]);
          tracer_edge_b[k] = psy::exp(tracer_edge_b[k]);
        }
      for (int k = 2; k <= nlayers; ++k)
        dtracerdz[k] = wind_1d[k] > 0.0 ? tracer_edge_t[k] - tracer_edge_t[k - 1] : tracer_edge_b[k + 1] - tracer_edge_b[k];
    }
    for (int k = 1; k <= nlayers - 1; ++k) advective(0, k) = advective(0, k) + wind(0, k) * dtracerdz[k + 1];
  }
};

// polyh_w3_koren_kernel: the upwind-biased value of a W3 field on each side face with the Koren limiter, from the
// cross of five columns (centre, W, S, E, N); a constant reconstruction where the stencil is shorter.
struct polyh_w3_koren_kernel {
  static constexpr const char* name = "polyh_w3_koren";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_READWRITE, ANY_DISCONTINUOUS_SPACE(1)),  // reconstruction
                                              field(GH_REAL, GH_READ, W3, STENCIL(CROSS)));              // tracer
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& reconstruction,
                               const psy::in_stencil<>& tracer) const {
    constexpr int nfaces = 4, default_stencil_size = 5;
    const int nlayers = col.nlayers;
    const int point[nfaces][3] = {{4, 1, 2}, {5, 1, 3}, {2, 1, 4}, {3, 1, 5}};
    if (tracer.size() < default_stencil_size) {
      for (int df = 1; df <= nfaces; ++df)
        for (int k = 0; k < nlayers; ++k) reconstruction(0, (df - 1) * nlayers + k) = tracer(0, 0, k);
    } else {
      for (int df = 1; df <= nfaces; ++df)
        for (int k = 0; k < nlayers; ++k) {
          const r_def x = tracer(point[df - 1][1] - 1, 0, k) - tracer(point[df - 1][0] - 1, 0, k);
          const r_def y = tracer(point[df - 1][2] - 1, 0, k) - tracer(point[df - 1][1] - 1, 0, k);
          reconstruction(0, (df - 1) * nlayers + k) = koren_edge(tracer(point[df - 1][1] - 1, 0, k), x, y);
        }
    }
  }
};

// polyv_w3_koren_kernel: a W3 field's values on the bottom and top face of each cell, upwind Koren-limited (or,
// reversible, distance-weighted between neighbours), the column extended by constant values. `first_face` places
// the two faces in a field that holds more, as for poly1d_vert_w3_reconstruction_kernel.
struct polyv_w3_koren_kernel {
  static constexpr const char* name = "polyv_w3_koren";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),  // reconstruction
                                              field(GH_REAL, GH_READ, W3),                           // tracer
                                              field(GH_REAL, GH_READ, Wtheta),                       // theta_height
                                              scalar(GH_LOGICAL, GH_READ),                           // reversible
                                              scalar(GH_LOGICAL, GH_READ));                          // logspace
  static constexpr auto operates_on = CELL_COLUMN;
  int first_face = 0;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& reconstruction, const psy::in<>& tracer,
                               const psy::in<>& theta_height, const bool& reversible, const bool& logspace) const {
    const int nlayers = col.nlayers;
    constexpr int ext = 2;
    if (nlayers + 2 * ext + 1 > koren_max_levels) Kokkos::abort("polyv_w3_koren: too many layers");
    const r_def eps_r_tran = 2.220446049250313e-16;
    // tracer_1d and dz run from 1 - ext to nlayers + ext: offset by ext.
    r_def tracer_1d_s[koren_max_levels], dz_s[koren_max_levels];
    r_def* const tracer_1d = tracer_1d_s + ext;
    r_def* const dz = dz_s + ext;
    r_def tracer_edge_t[koren_max_levels], tracer_edge_b[koren_max_levels], zl[koren_max_levels];
    for (int k = 0; k <= nlayers; ++k) zl[k + 1] = theta_height(0, k);
    for (int k = 0; k <= nlayers - 1; ++k) tracer_1d[k + 1] = tracer(0, k);
    for (int k = 1; k <= nlayers; ++k) dz[k] = zl[k + 1] - zl[k];
    for (int k = 1 - ext; k <= 0; ++k) {
      tracer_1d[k] = tracer_1d[1];
      dz[k] = dz[1];
    }
    for (int k = nlayers + 1; k <= nlayers + ext; ++k) {
      tracer_1d[k] = tracer_1d[nlayers];
      dz[k] = dz[nlayers];
    }
    if (logspace)
      for (int k = 1 - ext; k <= nlayers + ext; ++k)
        tracer_1d[k] = psy::log(psy::fmax(eps_r_tran, psy::abs(tracer_1d[k])));
    if (reversible) {
      for (int k = 1; k <= nlayers; ++k) {
        r_def t1 = dz[k] + dz[k + 1];
        r_def t2 = dz[k] / t1;
        r_def t3 = 1.0 - t2;
        tracer_edge_t[k] = t3 * tracer_1d[k] + t2 * tracer_1d[k + 1];
        t1 = dz[k - 1] + dz[k];
        t2 = dz[k] / t1;
        t3 = 1.0 - t2;
        tracer_edge_b[k] = t2 * tracer_1d[k - 1] + t3 * tracer_1d[k];
      }
    } else {
      for (int k = 1; k <= nlayers; ++k) {
        r_def t1, t2, t3;
        interpolate_to_regular_grid(tracer_1d[k - 1], tracer_1d[k], tracer_1d[k + 1], dz[k - 1], dz[k], dz[k + 1], t1,
                                    t2, t3);
        tracer_edge_t[k] = koren_edge(t2, t2 - t1, t3 - t2);
        tracer_edge_b[k] = koren_edge(t2, t2 - t3, t1 - t2);
      }
    }
    if (logspace)
      for (int k = 1; k <= nlayers; ++k) {
        tracer_edge_t[k] = psy::exp(tracer_edge_t[k]);
        tracer_edge_b[k] = psy::exp(tracer_edge_b[k]);
      }
    for (int k = 0; k <= nlayers - 1; ++k) {
      reconstruction(0, first_face * nlayers + k) = tracer_edge_b[k + 1];
      reconstruction(0, (first_face + 1) * nlayers + k) = tracer_edge_t[k + 1];
    }
  }
};

// poly1d_vert_w3_reconstruction_kernel: the field on the bottom and top face of each cell from the cells of its
// column (precomputed weights; `logspace`: the product of powers, for positive quantities). `first_face` places the
// two faces in a field that holds more: the port reconstructs horizontally and vertically into one six-value field,
// the vertical faces after the four horizontal ones (the Fortran reconstructs them into a two-value field that
// combine_multidata_field_kernel then copies behind the horizontal ones), so the port passes 4.
struct poly1d_vert_w3_reconstruction_kernel {
  static constexpr const char* name = "poly1d_vert_w3_reconstruction";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),  // reconstruction
                                              field(GH_REAL, GH_READ, W3),                           // tracer
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(2)),  // coeff
                                              scalar(GH_INTEGER, GH_READ),                           // ndata
                                              scalar(GH_INTEGER, GH_READ),                           // global_order
                                              scalar(GH_LOGICAL, GH_READ));                          // logspace
  static constexpr auto operates_on = CELL_COLUMN;
  int first_face = 0;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& reconstruction, const psy::in<>& tracer,
                               const psy::in<>& coeff, const int& ndata, const int& global_order,
                               const bool& logspace) const {
    const int nlayers = col.nlayers;
    // Ensure that we reduce the order if there are only a few layers
    const int order = global_order < nlayers - 1 ? global_order : nlayers - 1;
    const int use_upwind = (order + 1) % 2;
    const int half = (order + 1) / 2;  // floor((order + 1) / 2)
    const r_def eps_r_tran = 2.220446049250313e-16;
    // Loop over bottom (f=0) and top (f=1) faces
    for (int f = 0; f < 2; ++f)
      for (int k = 0; k < nlayers; ++k) {
        // The cells used (the Fortran's stencil(:, k, f)), shifted to stay inside the column.
        int first = k - half + f * (1 - use_upwind);
        if (first < 0) first = 0;
        if (first + order > nlayers - 1) first = nlayers - 1 - order;
        r_def new_tracer = logspace ? 1.0 : 0.0;
        for (int p = 0; p <= order; ++p) {
          const r_def value = tracer(0, first + p);
          const r_def c = coeff(0, p + f * (global_order + 1) + k * ndata);
          if (logspace) {
            const r_def magnitude = psy::abs(value);
            new_tracer = new_tracer * psy::pow(magnitude > eps_r_tran ? magnitude : eps_r_tran, c);
          } else {
            new_tracer = new_tracer + c * value;
          }
        }
        reconstruction(0, (first_face + f) * nlayers + k) = new_tracer;
      }
  }
};

// horizontal_mass_flux_kernel: the flux through each side face, from the value reconstructed in the cell the wind
// blows out of (the reconstruction holds, for each cell, its values on the four faces).
struct horizontal_mass_flux_kernel {
  static constexpr const char* name = "horizontal_mass_flux";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_INC, ANY_W2),                          // mass_flux
                                              field(GH_REAL, GH_READ, ANY_W2),                         // wind
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(1)));    // reconstruction
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& mass_flux, const psy::in<>& wind,
                               const psy::in<>& reconstruction) const {
    constexpr int nfaces = 4;
    // Implied direction of outward normals dotted with basis functions: if u * u_dot_n > 0 this is the upwind cell
    const r_def v_dot_n[nfaces] = {-1.0, 1.0, 1.0, -1.0};
    for (int df = 0; df < nfaces; ++df)
      for (int k = 0; k < col.nlayers; ++k) {
        const r_def direction = wind(df, k) * v_dot_n[df];
        if (direction > 0.0)
          mass_flux(df, k) = mass_flux(df, k) + reconstruction(0, df * col.nlayers + k) * wind(df, k);
      }
  }
};

// vertical_mass_flux_kernel: the flux through each interior horizontal face, from the value reconstructed on the top
// of the cell below or the bottom of the cell above, whichever the wind blows out of. A W2V field (ndf 2) has the
// reconstruction's two vertical faces only; a W2 field (ndf 6) has the four horizontal faces first.
struct vertical_mass_flux_kernel {
  static constexpr const char* name = "vertical_mass_flux";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, ANY_W2),                         // mass_flux
                                              field(GH_REAL, GH_READ, ANY_W2),                          // wind
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(1)));     // reconstruction
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& mass_flux, const psy::in<>& wind,
                               const psy::in<>& reconstruction) const {
    const int nlayers = col.nlayers;
    // df of dof on face
    const int df = mass_flux.ndf() == 2 ? 0 : 4;
    const int offset = mass_flux.ndf() == 2 ? 0 : 4 * nlayers;
    mass_flux(df, 0) = 0.0;
    // Vertical flux, loop over edges ignoring the top and bottom face (where flux = 0)
    for (int k = 1; k <= nlayers - 1; ++k) {
      // Value from bottom face of cell above edge, and from the top face of cell below edge
      const int ijp2 = offset + nlayers + k - 1;
      const int ijp1 = offset + k;
      const r_def wgt = 0.5 - psy::copysign(0.5, wind(df, k));
      mass_flux(df, k) = wind(df, k) * (wgt * reconstruction(0, ijp1) + (1.0 - wgt) * reconstruction(0, ijp2));
    }
    mass_flux(df, nlayers) = 0.0;
  }
};

// poly1d_vert_adv_kernel: adds w d(tracer)/dz at the interior levels of a Wtheta column, from precomputed weights
// (an upwind-biased set when the order is odd). `global_order` is the order of the weights' table, `ndata` the
// number of weights per level.
struct poly1d_vert_adv_kernel {
  static constexpr const char* name = "poly1d_vert_adv";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_READWRITE, Wtheta),                       // advective
                                              field(GH_REAL, GH_READ, W2V),                               // wind
                                              field(GH_REAL, GH_READ, Wtheta),                            // tracer
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(1)),        // coeff
                                              scalar(GH_INTEGER, GH_READ),                                // ndata
                                              scalar(GH_INTEGER, GH_READ),                                // global_order
                                              scalar(GH_LOGICAL, GH_READ));                               // logspace
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& advective, const psy::in<>& wind,
                               const psy::in<>& tracer, const psy::in<>& coeff, const int& ndata,
                               const int& global_order, const bool& logspace) const {
    const int nlayers = col.nlayers;
    const r_def eps_r_tran = 2.220446049250313e-16;
    // Ensure that we reduce the order if there are only a few layers
    const int vertical_order = global_order < nlayers - 1 ? global_order : nlayers - 1;
    // If order is odd then we are using an upwind stencil -> use_upwind = 1
    const int use_upwind = vertical_order % 2;
    const int half = vertical_order / 2;  // floor(vertical_order / 2)
    for (int k = 1; k <= nlayers - 1; ++k) {
      // Adjust the stencil based upon the wind sign for upwind (odd order) reconstructions only:
      // upwind = nint(0.5 (1 + sign(1, w))), one for an upward (or zero) wind.
      const int upwind = psy::signbit(wind(0, k)) ? 0 : 1;
      const int upwind_offset = use_upwind * upwind;
      // The stencil k - half - upwind_offset + p, adjusted near the boundaries to avoid going out of bounds
      int first = k - half - upwind_offset;
      if (first < 0) first = 0;
      if (first + vertical_order > nlayers) first = nlayers - vertical_order;
      // Compute the derivative and the advective update
      r_def dpdz = 0.0;
      for (int p = 0; p <= vertical_order; ++p) {
        const r_def value = tracer(0, first + p);
        const r_def c = coeff(0, p + upwind_offset * (global_order + 1) + k * ndata);
        if (logspace) {
          // dp/dz = p * d(log(p))/dz
          const r_def magnitude = psy::abs(value);
          dpdz = dpdz + c * psy::log(magnitude > eps_r_tran ? magnitude : eps_r_tran);
        } else {
          dpdz = dpdz + c * value;
        }
      }
      if (logspace) dpdz = tracer(0, k) * dpdz;
      advective(0, k) = advective(0, k) + wind(0, k) * dpdz;
    }
  }
};

// poly_adv_update_kernel: u.grad(field) in the horizontal at each level of a Wtheta column, from the field
// reconstructed on the four side faces. Each face takes the value of whichever of its two cells is upwind (by
// wind_dir); the neighbour's value, on the face of the neighbour that this face is, is read through the stencil.
// The winds are the horizontal part of a W2 wind (w2_parts: the consistent-wind step passes W2H fields).
struct poly_adv_update_kernel {
  static constexpr const char* name = "poly_adv_update";
  static constexpr auto meta_args =
      psy::args(field(GH_REAL, GH_WRITE, Wtheta),                                          // advective
                field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(1), STENCIL(CROSS2D)),     // reconstruction
                field(GH_REAL, GH_READ, W2),                                               // wind
                field(GH_REAL, GH_READ, W2, STENCIL(CROSS2D)));                            // wind_dir
  static constexpr auto operates_on = CELL_COLUMN;
  static constexpr bool w2_parts = true;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& advective,
                               const psy::in_stencil2d<>& reconstruction, const psy::in<>& wind,
                               const psy::in_stencil2d<>& wind_dir) const {
    constexpr int nfaces = 4;
    const int nlayers = col.nlayers;
    const r_def v_dot_n[nfaces] = {-1.0, 1.0, 1.0, -1.0};
    // For each face of this cell, the face of the neighbouring cell that it is. If there is no neighbour (the face
    // is on the edge of the domain) the cell's own value is used.
    int opposite[nfaces];
    bool missing_neighbour[nfaces];
    for (int df = 0; df < nfaces; ++df) {
      opposite[df] = -1;
      missing_neighbour[df] = false;
      const int df1 = wind.index(df);
      if (wind_dir.size(df) > 1) {
        for (int df2 = 0; df2 < nfaces; ++df2)
          if (wind_dir.index(df, 1, df2) == df1) opposite[df] = df2;
      } else {
        opposite[df] = df;
        missing_neighbour[df] = true;
      }
    }
    const int direction_dofs[nfaces] = {0, 1, 0, 1};
    for (int k = 0; k <= nlayers; ++k) {
      // The wind at this level: the mean of the faces' values in the layers below and above.
      r_def uv[2], uv_dir[2];
      for (int d = 0; d < 2; ++d) {
        if (k == 0) {
          uv[d] = 0.25 * (wind(d, 0) + wind(d + 2, 0));
          uv_dir[d] = 0.25 * (wind_dir(0, 0, d, 0) + wind_dir(0, 0, d + 2, 0));
        } else if (k == nlayers) {
          uv[d] = 0.25 * (wind(d, k - 1) + wind(d + 2, k - 1));
          uv_dir[d] = 0.25 * (wind_dir(0, 0, d, k - 1) + wind_dir(0, 0, d + 2, k - 1));
        } else {
          uv[d] = 0.25 * (wind(d, k - 1) + wind(d, k) + wind(d + 2, k - 1) + wind(d + 2, k));
          uv_dir[d] = 0.25 * (wind_dir(0, 0, d, k - 1) + wind_dir(0, 0, d, k) + wind_dir(0, 0, d + 2, k - 1) +
                              wind_dir(0, 0, d + 2, k));
        }
      }
      r_def tracer[nfaces];
      for (int df = 0; df < nfaces; ++df) {
        const r_def direction = uv_dir[direction_dofs[df]] * v_dot_n[df];
        if (direction > 0.0 || missing_neighbour[df])
          tracer[df] = reconstruction(0, 0, 0, df * (nlayers + 1) + k);
        else
          tracer[df] = reconstruction(df, 1, 0, opposite[df] * (nlayers + 1) + k);
      }
      const r_def dtdx = tracer[E] - tracer[W];
      const r_def dtdy = tracer[N] - tracer[S];
      advective(0, k) = uv[0] * dtdx - uv[1] * dtdy;
    }
  }
};

// w3h_advective_update_kernel: adds m3_inv u.grad(tracer) in the horizontal to a W3 field, from the tracer
// reconstructed on the four side faces, each face taking the value from the upwind side.
struct w3h_advective_update_kernel {
  static constexpr const char* name = "w3h_advective_update";
  static constexpr auto meta_args =
      psy::args(field(GH_REAL, GH_READWRITE, W3),                                          // advective_increment
                field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(1), STENCIL(CROSS2D)),     // tracer
                field(GH_REAL, GH_READ, ANY_W2, STENCIL(CROSS2D)),                         // wind
                psy::operator_(GH_REAL, GH_READ, W3, W3));                                 // m3_inv
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& advective_increment,
                               const psy::in_stencil2d<>& tracer, const psy::in_stencil2d<>& wind,
                               const psy::in_operator<>& m3_inv) const {
    constexpr int nfaces = 4;
    const int nlayers = col.nlayers;
    // For each face of this cell, the face of the neighbouring cell that it is. If there is no neighbour (the face
    // is on the edge of the domain) the cell's own value is used.
    int opposite[nfaces];
    bool missing_neighbour[nfaces];
    for (int df = 0; df < nfaces; ++df) {
      opposite[df] = -1;
      missing_neighbour[df] = false;
      const int df1 = wind.index(0, 0, df);
      if (wind.size(df) > 1) {
        for (int df2 = 0; df2 < nfaces; ++df2)
          if (wind.index(df, 1, df2) == df1) opposite[df] = df2;
      } else {
        opposite[df] = df;
        missing_neighbour[df] = true;
      }
    }
    for (int k = 0; k < nlayers; ++k) {
      // u * dt/dx
      const r_def u = 0.5 * (wind(0, 0, W, k) + wind(0, 0, E, k));
      r_def t_W, t_E, t_S, t_N;
      if (u > 0.0 && !missing_neighbour[W])
        t_W = tracer(W, 1, 0, opposite[W] * nlayers + k);
      else
        t_W = tracer(0, 0, 0, k);
      if (u <= 0.0 && !missing_neighbour[E])
        t_E = tracer(E, 1, 0, opposite[E] * nlayers + k);
      else
        t_E = tracer(0, 0, 0, 2 * nlayers + k);
      const r_def dtdx = t_E - t_W;
      // v * dt/dy
      const r_def v = -0.5 * (wind(0, 0, S, k) + wind(0, 0, N, k));
      if (v > 0.0 && !missing_neighbour[S])
        t_S = tracer(S, 1, 0, opposite[S] * nlayers + k);
      else
        t_S = tracer(0, 0, 0, nlayers + k);
      if (v <= 0.0 && !missing_neighbour[N])
        t_N = tracer(N, 1, 0, opposite[N] * nlayers + k);
      else
        t_N = tracer(0, 0, 0, 3 * nlayers + k);
      const r_def dtdy = t_N - t_S;
      advective_increment(0, k) = advective_increment(0, k) + m3_inv(k, 0, 0) * (u * dtdx + v * dtdy);
    }
  }
};

// w3v_advective_update_kernel: adds m3_inv w d(tracer)/dz to a W3 field, from the tracer reconstructed on the bottom
// and top face of each cell. With a W2V wind (ndf 2) the tracer holds the two vertical faces only; with a W2 wind
// (ndf 6) the four horizontal faces come first.
struct w3v_advective_update_kernel {
  static constexpr const char* name = "w3v_advective_update";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_READWRITE, W3),                        // advective_increment
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(1)),     // tracer
                                              field(GH_REAL, GH_READ, ANY_W2),                         // wind
                                              psy::operator_(GH_REAL, GH_READ, W3, W3));               // m3_inv
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& advective_increment,
                               const psy::in<>& tracer, const psy::in<>& wind, const psy::in_operator<>& m3_inv) const {
    const int nlayers = col.nlayers;
    const int df = wind.ndf() == 2 ? 0 : 4;
    const int offset = wind.ndf() == 2 ? 0 : 4 * nlayers;
    for (int k = 0; k < nlayers; ++k) {
      const r_def w = 0.5 * (wind(df, k) + wind(df, k + 1));
      r_def t_D, t_U;
      if (w > 0.0 && k > 0)
        t_D = tracer(0, offset + nlayers + k - 1);
      else
        t_D = tracer(0, offset + k);
      if (w <= 0.0 && k < nlayers - 1)
        t_U = tracer(0, offset + k + 1);
      else
        t_U = tracer(0, offset + nlayers + k);
      const r_def dtdz = t_U - t_D;
      advective_increment(0, k) = advective_increment(0, k) + m3_inv(k, 0, 0) * w * dtdz;
    }
  }
};

// x**n for the small whole powers the monomials use, as the Fortran does it.
LFRIC_KERNEL r_def int_power(const r_def x, const int n) {
  r_def y = (n % 2) ? x : 1.0, base = x;
  for (int m = n >> 1; m > 0; m >>= 1) {
    base = base * base;
    if (m % 2) y = y * base;
  }
  return y;
}

// poly1d_vert_flux_coeffs_kernel: for each level of a column, the weights of the cells nearest it in the value
// reconstructed at that level, from a polynomial fitted to the cells' means. With an odd number of cells there are
// two sets per level, one biased each way. coeff is a Wtheta multidata field, ndata values per level (ndata first):
// level k, set `direction`, cell p at k * ndata + direction * (global_order + 1) + p.
struct poly1d_vert_flux_coeffs_kernel {
  static constexpr const char* name = "poly1d_vert_flux_coeffs";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),   // coeff
                                              field(GH_REAL, GH_READ, psy::Wtheta),                   // height
                                              psy::scalar(GH_INTEGER, GH_READ),                       // ndata
                                              psy::scalar(GH_INTEGER, GH_READ));                      // global_order
  static constexpr auto meta_funcs = psy::funcs(psy::func(psy::Wtheta, psy::GH_BASIS));
  static constexpr auto gh_shape = psy::GH_QUADRATURE_XYoZ;
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& coeff, const psy::in<>& height,
                               const int ndata, const int global_order, const psy::Basis& basis_wx,
                               const psy::Quadrature& qr) const {
    constexpr int max_np = lfric::kernels::max_ndf_local;
    const int nlayers = col.nlayers, ndf_wx = height.ndf(), nqp_h = qr.nqp_h, nqp_v = qr.nqp_v;
    // Ensure that we reduce the order if there are only a few layers
    const int vertical_order = psy::min(global_order, nlayers - 1);
    const int np = vertical_order + 1;
    // If the order is even then we are using an upwind stencil -> use_upwind = 1; if it is odd then a centred one
    const int use_upwind = (vertical_order + 1) % 2;
    // The middle horizontal point of the rule (the Fortran's qh0, zero-based)
    const int qh0 = (nqp_h + 1) / 2 - 1;
    int stencil[max_np];
    for (int k = 0; k <= nlayers; ++k) {
      for (int df = 0; df < ndata; ++df) coeff(0, k * ndata + df) = 0.0;
      const r_def z0 = height(0, k);
      for (int direction = 0; direction <= use_upwind; ++direction) {
        // Compute the stencil of points required (floor((vertical_order + 1) / 2) of a non-negative whole number)
        for (int p = 0; p <= vertical_order; ++p) stencil[p] = k - (vertical_order + 1) / 2 + p;
        // Adjust the stencil in the upwind direction unless at the top boundary
        if (k < nlayers)
          for (int p = 0; p < np; ++p) stencil[p] = stencil[p] - direction;
        // Adjust stencil near boundaries to avoid going out of bounds
        int kmin = stencil[0];
        for (int p = 1; p < np; ++p) kmin = psy::min(kmin, stencil[p]);
        if (kmin < 0)
          for (int p = 0; p < np; ++p) stencil[p] = stencil[p] - kmin;
        int kmax = stencil[0];
        for (int p = 1; p < np; ++p) kmax = psy::max(kmax, stencil[p]);
        kmax = kmax - (nlayers - 1);
        if (kmax > 0)
          for (int p = 0; p < np; ++p) stencil[p] = stencil[p] - kmax;
        // Compute the coefficients of each cell in the stencil: the monomials integrated over each cell
        r_def monomial[max_np][max_np], inv_monomial[max_np][max_np];
        for (int p = 0; p < np; ++p)
          for (int j = 0; j < np; ++j) monomial[p][j] = 0.0;
        for (int qp = 0; qp < nqp_v; ++qp)
          for (int p = 0; p < np; ++p) {
            r_def z = 0.0;
            for (int df = 0; df < ndf_wx; ++df) z = z + height(df, stencil[p]) * basis_wx(0, df, qh0 + qp * nqp_h);
            z = z - z0;
            for (int j = 0; j < np; ++j) monomial[p][j] = monomial[p][j] + qr.wqp_v(qp) * int_power(z, j);
          }
        lfric::kernels::matrix_invert_lu(monomial, inv_monomial, np);
        // alpha = MATMUL(inv_monomial, unit vector p): its first element is inv_monomial(1, p)
        const int first = k * ndata + direction * (global_order + 1);
        for (int p = 0; p < np; ++p) coeff(0, first + p) = inv_monomial[0][p];
        // Normalise so that the coefficients sum to one
        r_def sum = 0.0;
        for (int p = 0; p < np; ++p) sum = sum + coeff(0, first + p);
        const r_def total_coeff = 1.0 / sum;
        for (int p = 0; p < np; ++p) coeff(0, first + p) = coeff(0, first + p) * total_coeff;
      }
    }
  }
};

// poly1d_vert_adv_coeffs_kernel: at each interior level, the weights of the nearest levels in the vertical
// derivative there, from a polynomial through the point values. An odd order has an even number of points, so two
// sets: one for each direction of the wind. coeff as above: level k, set `direction`, point p at
// k * ndata + direction * (order + 1) + p; the bottom and top levels hold zeros.
struct poly1d_vert_adv_coeffs_kernel {
  static constexpr const char* name = "poly1d_vert_adv_coeffs";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),   // coeff
                                              field(GH_REAL, GH_READ, ANY_SPACE(1)),                  // height
                                              psy::scalar(GH_INTEGER, GH_READ),                       // ndata
                                              psy::scalar(GH_INTEGER, GH_READ));                      // order
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& coeff, const psy::in<>& height,
                               const int ndata, const int order) const {
    constexpr int max_np = lfric::kernels::max_ndf_local;
    const int nlayers = col.nlayers;
    // Ensure that we reduce the order if there are only a few layers
    const int vertical_order = psy::min(order, nlayers - 1);
    const int np = vertical_order + 1;
    // If the order is odd then we are using an upwind stencil -> use_upwind = 1; if it is even then a centred one
    const int use_upwind = vertical_order % 2;
    int stencil[max_np];
    r_def z[max_np];
    // Step 1: Compute the coefficients of each point in the stencil for each cell when this is the upwind cell
    for (int df = 0; df < ndata; ++df) coeff(0, df) = 0.0;
    for (int k = 1; k <= nlayers - 1; ++k) {
      for (int df = 0; df < ndata; ++df) coeff(0, k * ndata + df) = 0.0;
      for (int direction = 0; direction <= use_upwind; ++direction) {
        // Compute the stencil of points required (floor(vertical_order / 2) of a non-negative whole number),
        // adjusted in the upwind direction
        for (int p = 0; p <= vertical_order; ++p) stencil[p] = k - vertical_order / 2 + p - direction;
        // Adjust stencil near boundaries to avoid going out of bounds
        int kmin = stencil[0];
        for (int p = 1; p < np; ++p) kmin = psy::min(kmin, stencil[p]);
        if (kmin < 0)
          for (int p = 0; p < np; ++p) stencil[p] = stencil[p] - kmin;
        int kmax = stencil[0];
        for (int p = 1; p < np; ++p) kmax = psy::max(kmax, stencil[p]);
        kmax = kmax - nlayers;
        if (kmax > 0)
          for (int p = 0; p < np; ++p) stencil[p] = stencil[p] - kmax;
        // Local coordinate, scaled by the spacing of the levels either side
        for (int p = 0; p < np; ++p) z[p] = height(0, stencil[p]) - height(0, k);
        const r_def idz = 2.0 / (height(0, k + 1) - height(0, k - 1));
        for (int p = 0; p < np; ++p) z[p] = z[p] * idz;
        r_def monomial[max_np][max_np], inv_monomial[max_np][max_np];
        for (int i = 0; i < np; ++i)
          for (int j = 0; j < np; ++j) monomial[i][j] = j == 0 ? 1.0 : int_power(z[i], j);
        lfric::kernels::matrix_invert_lu(monomial, inv_monomial, np);
        // alpha = MATMUL(inv_monomial, unit vector p): its second element is inv_monomial(2, p)
        for (int p = 0; p < np; ++p) coeff(0, k * ndata + direction * (order + 1) + p) = inv_monomial[1][p];
      }
    }
    for (int df = 0; df < ndata; ++df) coeff(0, nlayers * ndata + df) = 0.0;
  }
};

// init_remap_on_extended_mesh_kernel (linear remap): for a halo cell in another panel than the process's first
// cell, the two cells of the halo panel, along the line through it in the direction that crosses the edge, nearest
// its extended position, and the linear interpolation weights. The line is one CROSS2D branch then the opposite one
// without its centre; the cells are stored as their positions in it, zero-based (the Fortran's are one-based), as
// remap_on_extended_mesh_kernel reads them. A halo cell in the owned panel gets weights (1, 0) and positions (0, 0).
// With linear_remap false (panel_edge_high_order) the four nearest cells and the cubic weights (ndata 4).
struct init_remap_on_extended_mesh_kernel {
  static constexpr const char* name = "init_remap_on_extended_mesh";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr int max_line = 64;  // cells in the 1D stencil
  static constexpr r_def large_real_positive = 1.7976931348623157e308;  // huge(1.0_r_def)
  static constexpr auto meta_args =
      psy::args(field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),                          // remap_weights
                field(GH_INTEGER, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),                       // remap_indices
                field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(9)),                               // chi_ext
                field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(9), STENCIL(CROSS2D)),             // chi
                field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3), STENCIL(CROSS2D)),         // panel_id
                scalar(GH_LOGICAL, GH_READ),                                                   // linear_remap
                scalar(GH_INTEGER, GH_READ));                                                  // ndata
  static constexpr auto meta_funcs = psy::funcs(psy::func(ANY_SPACE(9), psy::GH_BASIS));
  static constexpr auto gh_shape = GH_EVALUATOR;
  static constexpr auto operates_on = HALO_CELL_COLUMN;
  static constexpr bool stencil_clipped_at_halo = true;

  LFRIC_KERNEL void operator()(const psy::Column&, const psy::out<>& remap_weights, const psy::out<int>& remap_indices,
                               const psy::in_vector<3>& chi_ext, const psy::in_stencil2d_vector<3>& chi,
                               const psy::in_stencil2d<>& panel_id, const bool& linear_remap, const int& ndata,
                               const psy::Basis& basis_wx) const {
    const int owned_panel = static_cast<int>(panel_id.data(0));
    const int halo_panel = static_cast<int>(panel_id(0, 0, 0, 0));
    if (halo_panel == owned_panel) {
      remap_weights(0, 0) = 1.0;
      remap_indices(0, 0) = 0;
      for (int n = 1; n < ndata; ++n) {
        remap_weights(0, n) = 0.0;
        remap_indices(0, n) = 0;
      }
      return;
    }
    const int panel_edge = 10 * owned_panel + halo_panel;
    int interp_dir = 1;  // 0 alpha, 1 beta
    switch (panel_edge) {
      case 15: case 16: case 25: case 26: case 32: case 34: case 41: case 43: case 51: case 53: case 62: case 64:
        interp_dir = 0;
        break;
      default: break;
    }
    int alpha_dir = 0, beta_dir = 1;  // branches (W, S, E, N = 0..3)
    switch (panel_edge) {
      case 14: case 16: case 23: case 25: case 32: case 35: case 41: case 46: case 52: case 53: case 61: case 64:
        alpha_dir = 1;
        beta_dir = 0;
        break;
      default: break;
    }
    const int dir = interp_dir == 0 ? alpha_dir : beta_dir;
    const int n1 = chi.size(dir), ncells_in_stencil = n1 + chi.size(dir + 2) - 1;
    if (ncells_in_stencil > max_line) Kokkos::abort("init_remap_on_extended_mesh: stencil too long");
    // position n of the line: (branch, index in the branch)
    const auto branch_of = [&](const int n) { return n < n1 ? dir : dir + 2; };
    const auto index_of = [&](const int n) { return n < n1 ? n : n - n1 + 1; };
    const int ndf = chi_ext.ndf();
    r_def abh[3] = {0.0, 0.0, 0.0};
    for (int df = 0; df < ndf; ++df) {
      abh[0] = abh[0] + chi_ext(0, df, 0) * basis_wx(0, df, 0);
      abh[1] = abh[1] + chi_ext(1, df, 0) * basis_wx(0, df, 0);
    }
    const r_def x0 = abh[interp_dir];
    r_def x1[max_line], dx[max_line];
    for (int n = 0; n < ncells_in_stencil; ++n) {
      const int b = branch_of(n), i = index_of(n);
      const int panel = static_cast<int>(panel_id(b, i, 0, 0));
      if (halo_panel != panel) {
        x1[n] = large_real_positive;
      } else {
        r_def p[3] = {0.0, 0.0, 0.0};
        for (int df = 0; df < ndf; ++df) {
          p[0] = p[0] + chi(0, b, i, df, 0) * basis_wx(0, df, 0);
          p[1] = p[1] + chi(1, b, i, df, 0) * basis_wx(0, df, 0);
          p[2] = p[2] + chi(2, b, i, df, 0) * basis_wx(0, df, 0);
        }
        p[2] = p[2] + 1.0;  // unit radius
        r_def x, y, z;
        lfric::coords::alphabetar2xyz(p[0], p[1], p[2], panel, x, y, z);
        lfric::coords::xyz2alphabetar(x, y, z, owned_panel, p[0], p[1], p[2]);
        x1[n] = p[interp_dir];
      }
    }
    for (int n = 0; n < ncells_in_stencil; ++n) dx[n] = Kokkos::fabs(x1[n] - x0);
    const auto minloc = [&]() {  // the first minimum, as MINLOC
      int best = 0;
      for (int n = 1; n < ncells_in_stencil; ++n)
        if (dx[n] < dx[best]) best = n;
      return best;
    };
    const int id1 = minloc();
    dx[id1] = large_real_positive;
    const int id2 = minloc();
    if (linear_remap) {
      remap_weights(0, 0) = (x0 - x1[id2]) / (x1[id1] - x1[id2]);
      remap_weights(0, 1) = (x0 - x1[id1]) / (x1[id2] - x1[id1]);
      remap_indices(0, 0) = id1;
      remap_indices(0, 1) = id2;
      return;
    }
    // Cubic: the next two closest points as well, and the Lagrange weights.
    dx[id2] = large_real_positive;
    const int id3 = minloc();
    dx[id3] = large_real_positive;
    const int id4 = minloc();
    remap_weights(0, 0) = (x0 - x1[id2]) / (x1[id1] - x1[id2]) * (x0 - x1[id3]) / (x1[id1] - x1[id3]) *
                          (x0 - x1[id4]) / (x1[id1] - x1[id4]);
    remap_weights(0, 1) = (x0 - x1[id1]) / (x1[id2] - x1[id1]) * (x0 - x1[id3]) / (x1[id2] - x1[id3]) *
                          (x0 - x1[id4]) / (x1[id2] - x1[id4]);
    remap_weights(0, 2) = (x0 - x1[id1]) / (x1[id3] - x1[id1]) * (x0 - x1[id2]) / (x1[id3] - x1[id2]) *
                          (x0 - x1[id4]) / (x1[id3] - x1[id4]);
    remap_weights(0, 3) = (x0 - x1[id1]) / (x1[id4] - x1[id1]) * (x0 - x1[id2]) / (x1[id4] - x1[id2]) *
                          (x0 - x1[id3]) / (x1[id4] - x1[id3]);
    remap_indices(0, 0) = id1;
    remap_indices(0, 1) = id2;
    remap_indices(0, 2) = id3;
    remap_indices(0, 3) = id4;
  }
};

// remap_on_extended_mesh_kernel: for a halo cell in another panel of the cubed sphere, the field interpolated to the
// cell's position on the extended mesh of the owned panel, from the cells of the line through it that runs along
// the panel edge (the two branches of the cross stencil in that direction, joined). The weights and the positions
// in that line are precomputed (init_remap_on_extended_mesh): 2 per cell for the linear remap, 4 for the cubic.
// The stencil is deeper than the halo may be: the branches stop at the edge of the halo.
struct remap_on_extended_mesh_kernel {
  static constexpr const char* name = "remap_on_extended_mesh";
  static constexpr auto meta_args =
      psy::args(field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),                      // remap_field
                field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(1), STENCIL(CROSS2D)),     // field
                field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(2)),                       // remap_weights
                field(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(2)),                    // remap_indices
                field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),                       // panel_id
                scalar(GH_INTEGER, GH_READ),                                               // ndata
                scalar(GH_LOGICAL, GH_READ),                                               // monotone
                scalar(GH_LOGICAL, GH_READ),                                               // enforce_minvalue
                scalar(GH_REAL, GH_READ));                                                 // minvalue
  static constexpr auto operates_on = HALO_CELL_COLUMN;
  static constexpr bool stencil_clipped_at_halo = true;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& remap_field, const psy::in_stencil2d<>& field,
                               const psy::in<>& remap_weights, const psy::in<int>& remap_indices,
                               const psy::in<>& panel_id, const int& ndata, const bool& monotone,
                               const bool& enforce_minvalue, const r_def& minvalue) const {
    // Assume the first entry in panel id corresponds to an owned (not halo) cell
    const int owned_panel = static_cast<int>(panel_id.dof(0));
    // Panel id for this column
    const int halo_panel = static_cast<int>(panel_id(0, 0));
    // nl = nlayers for Wtheta fields (ndf 2), nlayers - 1 for W3 fields (ndf 1)
    const int nl = (col.nlayers - 1) + (remap_field.ndf() - 1);
    // Only need to remap if the halo is on a different panel to the owned cell (otherwise the remapped field is
    // identical to the original field)
    if (halo_panel != owned_panel) {
      // Interpolation direction (alpha or beta): the first digit of panel_edge is the panel we are interpolating to
      // and the second is the one we are interpolating from.
      const int panel_edge = 10 * owned_panel + halo_panel;
      bool interp_alpha = false;
      switch (panel_edge) {
        case 15: case 16: case 25: case 26: case 32: case 34: case 41: case 43: case 51: case 53: case 62: case 64:
          interp_alpha = true;
          break;
        default:  // 12, 14, 21, 23, 35, 36, 45, 46, 52, 54, 61, 63
          break;
      }
      // The stencil branches are ordered (W, S, E, N) on the halo cell's own panel, with (W, E) its alpha direction
      // and (S, N) its beta direction; these need not be the owned panel's directions.
      int alpha_dir_id = 0, beta_dir_id = 1;
      switch (panel_edge) {
        case 14: case 16: case 23: case 25: case 32: case 35: case 41: case 46: case 52: case 53: case 61: case 64:
          // Change in orientation of alpha and beta directions
          alpha_dir_id = 1;
          beta_dir_id = 0;
          break;
        default:
          break;
      }
      const int dir_id = interp_alpha ? alpha_dir_id : beta_dir_id;
      // The combined 1D stencil: the cells of branch dir_id (the cell itself first), then those of the opposite
      // branch without the cell. value(n, k) is the field in cell n of it at level k.
      const int first_branch = field.size(dir_id);
      const auto value = [&](const int n, const int k) {
        return n < first_branch ? field(dir_id, n, 0, k) : field(dir_id + 2, n - first_branch + 1, 0, k);
      };
      if (ndata == 2) {
        for (int k = 0; k <= nl; ++k)
          remap_field(0, k) = remap_weights(0, 0) * value(remap_indices(0, 0), k) +
                              remap_weights(0, 1) * value(remap_indices(0, 1), k);
      } else if (monotone) {
        for (int k = 0; k <= nl; ++k) {
          r_def field_in_stencil[4];
          for (int n = 0; n < 4; ++n) field_in_stencil[n] = value(remap_indices(0, n), k);
          r_def min_value_in_stencil = field_in_stencil[0], max_value_in_stencil = field_in_stencil[0];
          for (int n = 1; n < 4; ++n) {
            min_value_in_stencil = psy::min(min_value_in_stencil, field_in_stencil[n]);
            max_value_in_stencil = psy::max(max_value_in_stencil, field_in_stencil[n]);
          }
          remap_field(0, k) = remap_weights(0, 0) * field_in_stencil[0] + remap_weights(0, 1) * field_in_stencil[1] +
                              remap_weights(0, 2) * field_in_stencil[2] + remap_weights(0, 3) * field_in_stencil[3];
          remap_field(0, k) = psy::max(min_value_in_stencil, psy::min(max_value_in_stencil, remap_field(0, k)));
        }
      } else {
        for (int k = 0; k <= nl; ++k)
          remap_field(0, k) = remap_weights(0, 0) * value(remap_indices(0, 0), k) +
                              remap_weights(0, 1) * value(remap_indices(0, 1), k) +
                              remap_weights(0, 2) * value(remap_indices(0, 2), k) +
                              remap_weights(0, 3) * value(remap_indices(0, 3), k);
      }
      if (enforce_minvalue)
        for (int k = 0; k <= nl; ++k) remap_field(0, k) = psy::max(remap_field(0, k), minvalue);
    } else {
      // Halo value is on same panel as the owned cell
      for (int k = 0; k <= nl; ++k) remap_field(0, k) = field(0, 0, 0, k);
    }
  }
};


// ---------------------------------------------------------------------------
// Horizontal reconstruction coefficients (poly1d_flux_coeffs, poly1d_advective_coeffs, poly2d_flux_coeffs,
// poly2d_advective_coeffs): for every column, from the coordinates of the top layer, the weights that turn the
// cell means of a stencil into the value reconstructed on each side face (W3) or top edge (Wtheta). Each kernel
// runs on the 2D mesh (the coefficient field, one layer, ndata values per cell) and reads the 3D-mesh coordinates,
// mass-matrix diagonal and panel ids through stencils; `nlayers` is the 3D mesh's.
// ---------------------------------------------------------------------------

namespace coeffs_detail {

struct V3 {
  r_def v[3];
  LFRIC_KERNEL r_def& operator[](const int i) { return v[i]; }
  LFRIC_KERNEL const r_def& operator[](const int i) const { return v[i]; }
};

// cross_product_mod
LFRIC_KERNEL V3 cross_product(const V3& x, const V3& y) {
  return {{x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0]}};
}
LFRIC_KERNEL r_def dot_product(const V3& x, const V3& y) {
  r_def s = 0.0;
  for (int i = 0; i < 3; ++i) s = s + x[i] * y[i];
  return s;
}
LFRIC_KERNEL r_def magnitude(const V3& x) { return psy::sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]); }

// chir2xyz for the transforms the port has: Cartesian coordinates as they are, the cubed sphere's
// (alpha, beta, radius) on panel ipanel, or a limited area's (longitude, latitude, radius), rotated.
// (Stretched meshes are refused on the host.)
LFRIC_KERNEL V3 chir2xyz(const V3& chi, const int ipanel, const lfric::coords::ChiTransform& transform) {
  V3 out;
  lfric::coords::chir2xyz(transform, chi[0], chi[1], chi[2], ipanel, out[0], out[1], out[2]);
  return out;
}

// The coordinates at basis point `point` of stencil cell `stencil`, layer k, of a component-major chi stencil:
// x(:) = x(:) + (/ chi1(ijk), chi2(ijk), chi3(ijk) /)*basis(1, df, point).
template <class Chi, class BasisValue>
LFRIC_KERNEL V3 coordinates_at(const Chi& chi, const int stencil, const int k, const BasisValue& basis) {
  V3 x{{0.0, 0.0, 0.0}};
  for (int df = 0; df < chi.ndf(); ++df) {
    const r_def b = basis(df);
    for (int c = 0; c < 3; ++c) x[c] = x[c] + chi(c, stencil, df, k) * b;
  }
  return x;
}

// poly_helper_functions_mod local_distance_1d: the signed distance of x1 from x0 along the line through them (xn its
// normal), across the periodic boundary of a plane where that is shorter.
LFRIC_KERNEL r_def local_distance_1d(const V3& x0, const V3& x1, const V3& xn, const r_def domain_x,
                                     const r_def domain_y, const bool spherical) {
  if (spherical) {
    const r_def eps = 2.220446049250313e-16;
    const r_def m0 = magnitude(x0), m1 = magnitude(x1);
    const V3 y0{{x0[0] / m0, x0[1] / m0, x0[2] / m0}}, y1{{x1[0] / m1, x1[1] / m1, x1[2] / m1}};
    V3 xn1 = cross_product(y0, y1);
    const r_def mag = magnitude(xn1);
    if (mag > eps) xn1 = V3{{xn1[0] / mag, xn1[1] / mag, xn1[2] / mag}};
    return psy::asin(mag) * dot_product(xn, xn1);
  }
  V3 dx{{x1[0] - x0[0], x1[1] - x0[1], x1[2] - x0[2]}};
  if (psy::abs(dx[0]) > 0.5 * domain_x) dx[0] = dx[0] - psy::copysign(1.0, dx[0]) * domain_x;
  if (psy::abs(dx[1]) > 0.5 * domain_y) dx[1] = dx[1] - psy::copysign(1.0, dx[1]) * domain_y;
  return -dx[0] * xn[1] + dx[1] * xn[0];
}

// local_distance_2d: the position of x1 relative to x0 in a local plane whose first axis xn fixes.
struct XY {
  r_def x[2];
};
LFRIC_KERNEL XY local_distance_2d(const V3& x0, const V3& x1, const V3& xn, const r_def domain_x, const r_def domain_y,
                                  const bool spherical) {
  if (!spherical) {
    V3 dx{{x1[0] - x0[0], x1[1] - x0[1], x1[2] - x0[2]}};
    if (psy::abs(dx[0]) > 0.5 * domain_x) dx[0] = dx[0] - psy::copysign(1.0, dx[0]) * domain_x;
    if (psy::abs(dx[1]) > 0.5 * domain_y) dx[1] = dx[1] - psy::copysign(1.0, dx[1]) * domain_y;
    return {{-dx[0] * xn[1] + dx[1] * xn[0], -dx[1] * xn[1] + dx[0] * xn[0]}};
  }
  const r_def eps = 2.220446049250313e-16;
  const r_def m0 = magnitude(x0), m1 = magnitude(x1);
  const V3 y0{{x0[0] / m0, x0[1] / m0, x0[2] / m0}}, y1{{x1[0] / m1, x1[1] / m1, x1[2] / m1}};
  V3 xn1 = cross_product(y0, y1);
  const r_def mag = magnitude(xn1);
  if (mag > eps) xn1 = V3{{xn1[0] / mag, xn1[1] / mag, xn1[2] / mag}};
  const r_def sinth = dot_product(y0, cross_product(xn, xn1));
  const r_def costh = dot_product(xn, xn1);
  return {{psy::asin(mag) * costh, psy::asin(mag) * sinth}};
}

// The monomial m of the 2D fit, in LFRic's order (1, x, y, x^2, xy, y^2, ...): its powers of x and y.
struct Powers {
  int px, py;
};
LFRIC_KERNEL r_def monomial_value(const XY& xx, const Powers p) {
  if (p.px == 0 && p.py == 0) return 1.0;
  if (p.px == 0) return int_power(xx.x[1], p.py);
  if (p.py == 0) return int_power(xx.x[0], p.px);
  return int_power(xx.x[0], p.px) * int_power(xx.x[1], p.py);
}
LFRIC_KERNEL void next_powers(Powers& p) {
  p.px = p.px - 1;
  p.py = p.py + 1;
  if (p.px < 0) {
    p.px = p.py;
    p.py = 0;
  }
}

// The 2D kernels are ported for order 2: a 3 x 3 stencil and 6 monomials (MATMUL's summation order was measured
// for those shapes only: science/gfortran_matmul.hpp).
inline constexpr int poly2d_stencil_size = 9, poly2d_nmonomial = 6;

using lfric::gfortran::matmul_element;  // MATMUL as gfortran's library sums it
using lfric::gfortran::matmul_region;

// poly_helper_functions_mod buildadvcoeff, for ns = 9 and nmonomial = 6: the integrals of each monomial over each
// stencil cell become the weights of the constrained least-squares fit.
LFRIC_KERNEL void buildadvcoeff(r_def int_monomial[poly2d_stencil_size][poly2d_nmonomial]) {
  constexpr int ns = poly2d_stencil_size, nmonomial = poly2d_nmonomial, ne = 1, nm = nmonomial + ne;
  using lfric::kernels::max_ndf_local;
  static_assert(nm <= max_ndf_local, "buildadvcoeff: the constrained system is larger than matrix_invert_lu takes");
  // l = int_monomial, lt = transpose(l), ltl = matmul(lt, l)
  r_def ltl[nmonomial][nmonomial];
  for (int i = 0; i < nmonomial; ++i)
    for (int j = 0; j < nmonomial; ++j)
      ltl[i][j] = matmul_element(
          ns, matmul_region(i, j, nmonomial, nmonomial), [&](const int l) { return int_monomial[l][i]; },
          [&](const int l) { return int_monomial[l][j]; });
  r_def m[max_ndf_local][max_ndf_local], minv[max_ndf_local][max_ndf_local];
  for (int i = 0; i < nmonomial; ++i) {
    for (int j = 0; j < nmonomial; ++j) m[i][j] = ltl[i][j];
    m[i][nmonomial] = int_monomial[0][i];  // lt(1:nmonomial, 1:ne)
    m[nmonomial][i] = int_monomial[0][i];  // l(1:ne, 1:nmonomial)
  }
  m[nmonomial][nmonomial] = 0.0;
  lfric::kernels::matrix_invert_lu(m, minv, nm);
  // r = (lt; e_1), q = matmul(minv, r), int_monomial = transpose(q(1:nmonomial, :))
  const auto r = [&](const int row, const int col) -> r_def {
    if (row < nmonomial) return int_monomial[col][row];
    return col == row - nmonomial ? 1.0 : 0.0;
  };
  r_def q[nmonomial][ns];
  for (int i = 0; i < nmonomial; ++i)
    for (int j = 0; j < ns; ++j)
      q[i][j] = matmul_element(nm, matmul_region(i, j, nm, ns), [&](const int l) { return minv[i][l]; },
                                        [&](const int l) { return r(l, j); });
  for (int i = 0; i < ns; ++i)
    for (int j = 0; j < nmonomial; ++j) int_monomial[i][j] = q[j][i];
}

// The 1D kernels' map from (point, face) to stencil cell: the cell, then pairs of neighbours going out along the
// CROSS stencil's W, E (or S, N) branches.
inline constexpr int poly1d_max_np = lfric::kernels::max_ndf_local;
LFRIC_KERNEL void poly1d_map(int map1d[poly1d_max_np][4], const int order, const int nfaces) {
  const int stencil_depth = order / 2;
  for (int face = 0; face < nfaces; ++face) {
    map1d[0][face] = 0;
    int depth = 1;
    const int face_mod = ((face + 2) % 2) * stencil_depth;  // mod(face + 1, 2) of the one-based face
    for (int stencil = 2; stencil <= stencil_depth + 1; ++stencil) {
      map1d[stencil + depth - 2][face] = stencil + face_mod - 1;
      map1d[stencil + depth - 1][face] = stencil + order + face_mod - 1;
      ++depth;
    }
  }
}

// The weights from a 1D fit: coeff(stencil + face * (order + 1)) = dot_product(monomial, beta) * area(stencil),
// beta = matmul(inv, delta_stencil) (column `stencil` of inv).
LFRIC_KERNEL void poly1d_face_weights(const psy::out<>& coeff, const int face, const int np, const r_def xx,
                                      const r_def inv[poly1d_max_np][poly1d_max_np] , const r_def area[]) {
  r_def monomial[poly1d_max_np];
  for (int stencil = 0; stencil < np; ++stencil) monomial[stencil] = stencil == 0 ? 1.0 : int_power(xx, stencil);
  for (int stencil = 0; stencil < np; ++stencil) {
    r_def dot = 0.0;
    for (int i = 0; i < np; ++i) dot = dot + monomial[i] * inv[i][stencil];
    coeff(0, stencil + face * np) = dot * area[stencil];
  }
}

}  // namespace coeffs_detail

// poly1d_flux_coeffs_kernel (oned_reconstruction, W3): for each side face of the column, the weights of the
// order + 1 cells in a line through the cell across that face, in the value reconstructed on it (at mid-height of
// the top layer), from a polynomial of degree `order` in the distance along the line fitted to the cell means.
struct poly1d_flux_coeffs_kernel {
  static constexpr const char* name = "poly1d_flux_coeffs";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args =
      psy::args(field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),                  // coeff
                field(GH_REAL, GH_READ, W3, STENCIL(CROSS)),                           // mdw3
                field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(1), STENCIL(CROSS)),       // chi
                field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3), STENCIL(CROSS)),   // panel_id
                scalar(GH_INTEGER, GH_READ),                                           // ndata
                scalar(GH_INTEGER, GH_READ),                                           // order
                scalar(GH_REAL, GH_READ),                                              // transform_radius
                scalar(GH_REAL, GH_READ),                                              // domain_x
                scalar(GH_REAL, GH_READ),                                              // domain_y
                scalar(GH_LOGICAL, GH_READ),                                           // extended_mesh
                scalar(GH_INTEGER, GH_READ));                                          // nlayers
  static constexpr auto meta_funcs = psy::funcs(psy::func(ANY_SPACE(1), psy::GH_BASIS));
  static constexpr auto operates_on = CELL_COLUMN;
  static constexpr auto gh_shape = psy::shapes(psy::GH_QUADRATURE_XYoZ, psy::GH_QUADRATURE_FACE);
  lfric::coords::ChiTransform transform;  // chir2xyz's coord_system, geometry and topology
  bool spherical;  // geometry == geometry_spherical

  LFRIC_KERNEL void operator()(const psy::Column&, const psy::out<>& coeff, const psy::in_stencil<>& mdw3,
                               const psy::in_stencil_vector<3>& chi, const psy::in_stencil<>& panel_id,
                               const int ndata, const int order, const r_def transform_radius, const r_def domain_x,
                               const r_def domain_y, const bool extended_mesh, const int nlayers,
                               const psy::Basis& basis_wx, const psy::FaceBasis& face_basis_wx,
                               const psy::Quadrature& qr, const psy::FaceQuadrature& qrf) const {
    using namespace coeffs_detail;
    const int ispherical = spherical ? 1 : 0;
    const int stencil_depth = order / 2;
    if (stencil_depth * 4 + 1 > mdw3.size()) {
      // The Fortran sets the whole field (coeff(:) = 0, coeff(1) = 1); the port this column only.
      for (int df = 0; df < ndata; ++df) coeff(0, df) = 0.0;
      coeff(0, 0) = 1.0;
      return;
    }
    const int nfaces_qr = qrf.nfaces;
    int map1d[poly1d_max_np][4];
    poly1d_map(map1d, order, nfaces_qr);
    const int nmonomial = order + 1, nqp_h = qr.nqp_h, nqp_v = qr.nqp_v;
    // qv0 = (nqp_v + 1) / 2, qh0 = nqp_v + qv0 (one-based): the cell centre at mid-height
    const int qv0 = (nqp_v + 1) / 2 - 1, qh0 = nqp_v + (nqp_v + 1) / 2 - 1;
    const int k = nlayers - 1;
    const auto at = [&](const int stencil, const int qh, const int qv) {
      return coordinates_at(chi, stencil, k, [&](const int df) { return basis_wx(0, df, qh + qv * nqp_h); });
    };
    const auto to_xyz = [&](V3 x, const int ipanel) {
      x[2] = x[2] + transform_radius;
      return chir2xyz(x, ipanel, transform);
    };
    const auto panel = [&](const int stencil) { return static_cast<int>(panel_id(stencil, 0, 0)); };

    int ipanel = extended_mesh ? static_cast<int>(panel_id.data(0)) : panel(0);
    const V3 x0 = to_xyz(at(0, qh0, qv0), ipanel);
    for (int df = 0; df < ndata; ++df) coeff(0, df) = 0.0;

    for (int face = 0; face < nfaces_qr; ++face) {
      r_def int_monomial[poly1d_max_np][poly1d_max_np], inv_int_monomial[poly1d_max_np][poly1d_max_np];
      for (int i = 0; i < nmonomial; ++i)
        for (int j = 0; j < nmonomial; ++j) int_monomial[i][j] = 0.0;
      if (!extended_mesh) ipanel = panel(face + 1);
      V3 x1 = to_xyz(at(face + 1, qh0, qv0), ipanel);
      x1[2] = ispherical * x1[2] + (1 - ispherical) * x0[2];
      V3 xn1 = cross_product(x0, x1);
      const r_def mag = psy::sqrt(xn1[0] * xn1[0] + xn1[1] * xn1[1] + xn1[2] * xn1[2]);
      for (int c = 0; c < 3; ++c) xn1[c] = xn1[c] / mag;

      r_def area[poly1d_max_np];
      for (int stencil = 0; stencil < order + 1; ++stencil) {
        const int e = map1d[stencil][face];
        area[stencil] = mdw3(e, 0, k);
        for (int qp = 0; qp < nqp_h; ++qp) {
          if (!extended_mesh) ipanel = panel(e);
          const V3 xq = to_xyz(at(e, qp, qv0), ipanel);
          const r_def xx = local_distance_1d(x0, xq, xn1, domain_x, domain_y, spherical);
          for (int m = 0; m < nmonomial; ++m) {
            const r_def fn = m == 0 ? 1.0 : int_power(xx, m);
            int_monomial[stencil][m] = int_monomial[stencil][m] + qr.wqp_h(qp) * fn * area[stencil];
          }
        }
      }
      lfric::kernels::matrix_invert_lu(int_monomial, inv_int_monomial, nmonomial);
      for (int qp = 0; qp < qrf.nqp_f; ++qp) {
        V3 xq = coordinates_at(chi, 0, k, [&](const int df) { return face_basis_wx(0, df, qp, face); });
        if (!extended_mesh) ipanel = panel(0);
        xq = to_xyz(xq, ipanel);
        const r_def xx = local_distance_1d(x0, xq, xn1, domain_x, domain_y, spherical);
        poly1d_face_weights(coeff, face, order + 1, xx, inv_int_monomial, area);
      }
    }
  }
};

// poly1d_advective_coeffs_kernel (oned_reconstruction, Wtheta): as poly1d_flux_coeffs at the top of the model, for
// the value at the middle of each top edge, with Gauss-Lobatto points over the cells and the Wtheta mass-matrix
// diagonal as the cell areas.
struct poly1d_advective_coeffs_kernel {
  static constexpr const char* name = "poly1d_advective_coeffs";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args =
      psy::args(field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),                  // coeff
                field(GH_REAL, GH_READ, Wtheta, STENCIL(CROSS)),                       // mdwt
                field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(1), STENCIL(CROSS)),       // chi
                field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3), STENCIL(CROSS)),   // panel_id
                scalar(GH_INTEGER, GH_READ),                                           // ndata
                scalar(GH_INTEGER, GH_READ),                                           // order
                scalar(GH_INTEGER, GH_READ),                                           // nfaces_h
                scalar(GH_REAL, GH_READ),                                              // transform_radius
                scalar(GH_REAL, GH_READ),                                              // domain_x
                scalar(GH_REAL, GH_READ),                                              // domain_y
                scalar(GH_LOGICAL, GH_READ),                                           // extended_mesh
                scalar(GH_INTEGER, GH_READ));                                          // nlayers
  static constexpr auto meta_funcs = psy::funcs(psy::func(ANY_SPACE(1), psy::GH_BASIS));
  static constexpr auto operates_on = CELL_COLUMN;
  static constexpr auto gh_shape = psy::shapes(psy::GH_QUADRATURE_XYoZ, psy::GH_QUADRATURE_EDGE);
  lfric::coords::ChiTransform transform;
  bool spherical;

  LFRIC_KERNEL void operator()(const psy::Column&, const psy::out<>& coeff, const psy::in_stencil<>& mdwt,
                               const psy::in_stencil_vector<3>& chi, const psy::in_stencil<>& panel_id,
                               const int ndata, const int order, const int nfaces_h, const r_def transform_radius,
                               const r_def domain_x, const r_def domain_y, const bool extended_mesh,
                               const int nlayers, const psy::Basis& basis_wx, const psy::FaceBasis& edge_basis_wx,
                               const psy::Quadrature& qr, const psy::EdgeQuadrature& qre) const {
    using namespace coeffs_detail;
    const int ispherical = spherical ? 1 : 0;
    const int stencil_depth = order / 2;
    if (stencil_depth * 4 + 1 > mdwt.size()) {
      // The Fortran sets the whole field (coeff(:) = 0, coeff(1) = 1); the port this column only.
      for (int df = 0; df < ndata; ++df) coeff(0, df) = 0.0;
      coeff(0, 0) = 1.0;
      return;
    }
    int map1d[poly1d_max_np][4];
    poly1d_map(map1d, order, nfaces_h);
    const int nmonomial = order + 1, nqp_h = qr.nqp_h, nqp_v = qr.nqp_v;
    const int qf0 = (nqp_h + 1) / 2 - 1;  // the middle horizontal point
    constexpr int vert_face = 4;           // the top edges follow the four bottom ones in the edge rule
    const int kx = nlayers - 1, qv = nqp_v - 1, k = nlayers;
    const auto at = [&](const int stencil, const int qh) {
      return coordinates_at(chi, stencil, kx, [&](const int df) { return basis_wx(0, df, qh + qv * nqp_h); });
    };
    const auto to_xyz = [&](V3 x, const int ipanel) {
      x[2] = x[2] + transform_radius;
      return chir2xyz(x, ipanel, transform);
    };
    const auto panel = [&](const int stencil) { return static_cast<int>(panel_id(stencil, 0, 0)); };

    int ipanel = panel(0);
    const V3 x0 = to_xyz(at(0, qf0), ipanel);
    for (int df = 0; df < ndata; ++df) coeff(0, df) = 0.0;

    for (int edge = 0; edge < nfaces_h; ++edge) {
      r_def int_monomial[poly1d_max_np][poly1d_max_np], inv_int_monomial[poly1d_max_np][poly1d_max_np];
      for (int i = 0; i < nmonomial; ++i)
        for (int j = 0; j < nmonomial; ++j) int_monomial[i][j] = 0.0;
      ipanel = extended_mesh ? static_cast<int>(panel_id.data(0)) : panel(edge + 1);
      const V3 x1 = to_xyz(at(edge + 1, qf0), ipanel);
      const V3 xs = cross_product(x0, x1);
      const V3 xp{{x0[1] - x1[1], x0[0] - x1[0], x0[0] * x1[1] - x0[1] * x1[0]}};
      V3 xn1;
      for (int c = 0; c < 3; ++c) xn1[c] = ispherical * xs[c] + (1 - ispherical) * xp[c];
      const r_def mag = psy::sqrt(xn1[0] * xn1[0] + xn1[1] * xn1[1] + xn1[2] * xn1[2]);
      for (int c = 0; c < 3; ++c) xn1[c] = xn1[c] / mag;

      r_def area[poly1d_max_np];
      for (int stencil = 0; stencil < order + 1; ++stencil) {
        const int e = map1d[stencil][edge];
        area[stencil] = mdwt(e, 0, k);
        if (k > 0 && k < nlayers) area[stencil] = area[stencil] + mdwt(e, 1, k - 1);
        for (int qp = 0; qp < nqp_h; ++qp) {
          if (!extended_mesh) ipanel = panel(e);
          V3 xq = to_xyz(at(e, qp), ipanel);
          xq[2] = ispherical * xq[2] + (1 - ispherical) * x0[2];
          const r_def xx = local_distance_1d(x0, xq, xn1, domain_x, domain_y, spherical);
          for (int m = 0; m < nmonomial; ++m) {
            const r_def fn = m == 0 ? 1.0 : int_power(xx, m);
            int_monomial[stencil][m] = int_monomial[stencil][m] + qr.wqp_h(qp) * fn * area[stencil];
          }
        }
      }
      lfric::kernels::matrix_invert_lu(int_monomial, inv_int_monomial, nmonomial);
      for (int qp = 0; qp < qre.nqp_e; ++qp) {
        V3 xq = coordinates_at(chi, 0, kx, [&](const int df) { return edge_basis_wx(0, df, qp, edge + vert_face); });
        ipanel = panel(0);
        xq = to_xyz(xq, ipanel);
        const r_def xx = local_distance_1d(x0, xq, xn1, domain_x, domain_y, spherical);
        poly1d_face_weights(coeff, edge, order + 1, xx, inv_int_monomial, area);
      }
    }
  }
};

// poly2d_flux_coeffs_kernel (W3): for each side face, the weight of every cell of the REGION stencil in the value
// reconstructed on that face, from a 2D polynomial of degree `order` fitted (least squares, exact for the cell
// itself) to the cell means, integrated over the face with its Gaussian points.
struct poly2d_flux_coeffs_kernel {
  static constexpr const char* name = "poly2d_flux_coeffs";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args =
      psy::args(field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),                  // coeff
                field(GH_REAL, GH_READ, W3, STENCIL(REGION)),                          // mdw3
                field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(1), STENCIL(REGION)),      // chi
                field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3), STENCIL(REGION)),  // panel_id
                scalar(GH_INTEGER, GH_READ),                                           // ndata
                scalar(GH_INTEGER, GH_READ),                                           // order
                scalar(GH_INTEGER, GH_READ),                                           // stencil_size
                scalar(GH_REAL, GH_READ),                                              // transform_radius
                scalar(GH_REAL, GH_READ),                                              // domain_x
                scalar(GH_REAL, GH_READ),                                              // domain_y
                scalar(GH_INTEGER, GH_READ));                                          // nlayers
  static constexpr auto meta_funcs = psy::funcs(psy::func(ANY_SPACE(1), psy::GH_BASIS));
  static constexpr auto operates_on = CELL_COLUMN;
  static constexpr auto gh_shape = psy::shapes(psy::GH_QUADRATURE_XYoZ, psy::GH_QUADRATURE_FACE);
  lfric::coords::ChiTransform transform;
  bool spherical;

  LFRIC_KERNEL void operator()(const psy::Column&, const psy::out<>& coeff, const psy::in_stencil<>& mdw3,
                               const psy::in_stencil_vector<3>& chi, const psy::in_stencil<>& panel_id,
                               const int ndata, const int order, const int stencil_size,
                               const r_def transform_radius, const r_def domain_x, const r_def domain_y,
                               const int nlayers, const psy::Basis& basis_wx, const psy::FaceBasis& face_basis_wx,
                               const psy::Quadrature& qr, const psy::FaceQuadrature& qrf) const {
    using namespace coeffs_detail;
    const int ispherical = spherical ? 1 : 0;
    const int nmonomial = (order + 1) * (order + 2) / 2;
    if (nmonomial != poly2d_nmonomial || stencil_size != poly2d_stencil_size) return;  // refused on the host
    const int nqp_h = qr.nqp_h, nqp_v = qr.nqp_v;
    const int qv0 = (nqp_v + 1) / 2 - 1, qh0 = (nqp_h + 1) / 2 - 1;
    const int k = nlayers - 1;
    const auto at = [&](const int stencil, const int qh, const int qv) {
      return coordinates_at(chi, stencil, k, [&](const int df) { return basis_wx(0, df, qh + qv * nqp_h); });
    };
    const auto to_xyz = [&](V3 x, const int ipanel) {
      x[2] = x[2] + transform_radius;
      return chir2xyz(x, ipanel, transform);
    };
    const auto panel = [&](const int stencil) { return static_cast<int>(panel_id(stencil, 0, 0)); };

    r_def area[poly2d_stencil_size], int_monomial[poly2d_stencil_size][poly2d_nmonomial];
    for (int s = 0; s < poly2d_stencil_size; ++s) {
      area[s] = 1.0;
      for (int m = 0; m < poly2d_nmonomial; ++m) int_monomial[s][m] = 0.0;
    }
    const V3 x0 = to_xyz(at(0, qh0, qv0), panel(0));
    V3 x1 = to_xyz(at(1, qh0, qv0), panel(1));
    x1[2] = ispherical * x1[2] + (1 - ispherical) * x0[2];
    V3 xn1 = cross_product(x0, x1);
    const r_def mag = psy::sqrt(xn1[0] * xn1[0] + xn1[1] * xn1[1] + xn1[2] * xn1[2]);
    for (int c = 0; c < 3; ++c) xn1[c] = xn1[c] / mag;
    for (int df = 0; df < ndata; ++df) coeff(0, df) = 0.0;

    const int cells_in_stencil = mdw3.size();
    for (int stencil = 0; stencil < cells_in_stencil; ++stencil) {
      area[stencil] = mdw3(stencil, 0, k);
      for (int qp = 0; qp < nqp_h; ++qp) {
        const V3 xq = to_xyz(at(stencil, qp, qv0), panel(stencil));
        const XY xx = local_distance_2d(x0, xq, xn1, domain_x, domain_y, spherical);
        Powers p{0, 0};
        for (int m = 0; m < nmonomial; ++m) {
          const r_def fn = monomial_value(xx, p);
          int_monomial[stencil][m] = int_monomial[stencil][m] + qr.wqp_h(qp) * fn * area[stencil];
          next_powers(p);
        }
      }
    }
    buildadvcoeff(int_monomial);

    for (int face = 0; face < qrf.nfaces; ++face)
      for (int qp = 0; qp < qrf.nqp_f; ++qp) {
        V3 xq = coordinates_at(chi, 0, k, [&](const int df) { return face_basis_wx(0, df, qp, face); });
        xq = to_xyz(xq, panel(0));
        const XY xx = local_distance_2d(x0, xq, xn1, domain_x, domain_y, spherical);
        for (int stencil = 0; stencil < cells_in_stencil; ++stencil) {
          r_def poly = 0.0;
          Powers p{0, 0};
          for (int m = 0; m < nmonomial; ++m) {
            poly = poly + int_monomial[stencil][m] * monomial_value(xx, p);
            next_powers(p);
          }
          const int ijp = stencil + face * stencil_size;
          coeff(0, ijp) = coeff(0, ijp) + qrf.wqp_f(qp, face) * poly * area[stencil];
        }
      }
  }
};

// poly2d_advective_coeffs_kernel (Wtheta): as poly2d_flux_coeffs at the top of the model, with Gauss-Lobatto points
// over the cells, the Wtheta mass-matrix diagonal as the cell areas, and the top edges' Gaussian points.
struct poly2d_advective_coeffs_kernel {
  static constexpr const char* name = "poly2d_advective_coeffs";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args =
      psy::args(field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),                  // coeff
                field(GH_REAL, GH_READ, Wtheta, STENCIL(REGION)),                      // mdwt
                field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(1), STENCIL(REGION)),      // chi
                field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3), STENCIL(REGION)),  // panel_id
                scalar(GH_INTEGER, GH_READ),                                           // ndata
                scalar(GH_INTEGER, GH_READ),                                           // order
                scalar(GH_INTEGER, GH_READ),                                           // nfaces_h
                scalar(GH_INTEGER, GH_READ),                                           // stencil_size
                scalar(GH_REAL, GH_READ),                                              // transform_radius
                scalar(GH_REAL, GH_READ),                                              // domain_x
                scalar(GH_REAL, GH_READ),                                              // domain_y
                scalar(GH_INTEGER, GH_READ));                                          // nlayers
  static constexpr auto meta_funcs = psy::funcs(psy::func(ANY_SPACE(1), psy::GH_BASIS));
  static constexpr auto operates_on = CELL_COLUMN;
  static constexpr auto gh_shape = psy::shapes(psy::GH_QUADRATURE_XYoZ, psy::GH_QUADRATURE_EDGE);
  lfric::coords::ChiTransform transform;
  bool spherical;

  LFRIC_KERNEL void operator()(const psy::Column&, const psy::out<>& coeff, const psy::in_stencil<>& mdwt,
                               const psy::in_stencil_vector<3>& chi, const psy::in_stencil<>& panel_id,
                               const int ndata, const int order, const int nfaces_h, const int stencil_size,
                               const r_def transform_radius, const r_def domain_x, const r_def domain_y,
                               const int nlayers, const psy::Basis& basis_wx, const psy::FaceBasis& edge_basis_wx,
                               const psy::Quadrature& qr, const psy::EdgeQuadrature& qre) const {
    using namespace coeffs_detail;
    const int ispherical = spherical ? 1 : 0;
    const r_def z0 = spherical ? 0.0 : 1.0;
    const int nmonomial = (order + 1) * (order + 2) / 2;
    if (nmonomial != poly2d_nmonomial || stencil_size != poly2d_stencil_size) return;  // refused on the host
    const int nqp_h = qr.nqp_h, nqp_v = qr.nqp_v;
    const int qf0 = (nqp_h + 1) / 2 - 1;
    constexpr int vert_face = 4;  // the top edges follow the four bottom ones in the edge rule
    const int kx = nlayers - 1, qv = nqp_v - 1, k = nlayers;
    const auto at = [&](const int stencil, const int qh) {
      return coordinates_at(chi, stencil, kx, [&](const int df) { return basis_wx(0, df, qh + qv * nqp_h); });
    };
    const auto to_xyz = [&](V3 x, const int ipanel) {
      x[2] = x[2] + transform_radius;
      return chir2xyz(x, ipanel, transform);
    };
    const auto panel = [&](const int stencil) { return static_cast<int>(panel_id(stencil, 0, 0)); };

    r_def area[poly2d_stencil_size], int_monomial[poly2d_stencil_size][poly2d_nmonomial];
    for (int s = 0; s < poly2d_stencil_size; ++s) {
      area[s] = 1.0;
      for (int m = 0; m < poly2d_nmonomial; ++m) int_monomial[s][m] = 0.0;
    }
    V3 x0 = to_xyz(at(0, qf0), panel(0));
    if (k == 0) x0[2] = x0[2] + z0;
    V3 x1 = to_xyz(at(1, qf0), panel(1));
    x1[2] = ispherical * x1[2] + (1 - ispherical) * x0[2];
    V3 xn1 = cross_product(x0, x1);
    const r_def mag = psy::sqrt(xn1[0] * xn1[0] + xn1[1] * xn1[1] + xn1[2] * xn1[2]);
    for (int c = 0; c < 3; ++c) xn1[c] = xn1[c] / mag;

    const int cells_in_stencil = mdwt.size();
    for (int stencil = 0; stencil < cells_in_stencil; ++stencil) {
      area[stencil] = mdwt(stencil, 0, k);
      if (k > 0 && k < nlayers) area[stencil] = area[stencil] + mdwt(stencil, 1, k - 1);
      for (int qp = 0; qp < nqp_h; ++qp) {
        V3 xq = to_xyz(at(stencil, qp), panel(stencil));
        if (k == 0) xq[2] = xq[2] + z0;
        const XY xx = local_distance_2d(x0, xq, xn1, domain_x, domain_y, spherical);
        Powers p{0, 0};
        for (int m = 0; m < nmonomial; ++m) {
          const r_def fn = monomial_value(xx, p);
          int_monomial[stencil][m] = int_monomial[stencil][m] + qr.wqp_h(qp) * fn * area[stencil];
          next_powers(p);
        }
      }
    }
    buildadvcoeff(int_monomial);
    for (int df = 0; df < ndata; ++df) coeff(0, df) = 0.0;

    for (int edge = 0; edge < nfaces_h; ++edge)
      for (int qp = 0; qp < qre.nqp_e; ++qp) {
        V3 xq = coordinates_at(chi, 0, kx, [&](const int df) { return edge_basis_wx(0, df, qp, edge + vert_face); });
        xq = to_xyz(xq, panel(0));
        const XY xx = local_distance_2d(x0, xq, xn1, domain_x, domain_y, spherical);
        for (int stencil = 0; stencil < cells_in_stencil; ++stencil) {
          r_def poly = 0.0;
          Powers p{0, 0};
          for (int m = 0; m < nmonomial; ++m) {
            poly = poly + int_monomial[stencil][m] * monomial_value(xx, p);
            next_powers(p);
          }
          const int ijp = stencil + edge * stencil_size;
          coeff(0, ijp) = coeff(0, ijp) + qre.wqp_e(qp, edge) * poly * area[stencil];
        }
      }
  }
};

}  // namespace gungho_model::transport_kernels
