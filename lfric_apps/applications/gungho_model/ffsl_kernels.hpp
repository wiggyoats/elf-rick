// Kernels of LFRic's flux-form semi-Lagrangian (FFSL) transport and its
// helpers on the shifted mesh: each a functor carrying the Fortran kernel's
// metadata, with an operator() for one column (or one dof), run by
// psy::invoke. Ports of the kernels named in each comment; see ffsl.cpp for
// the algorithms that call them. The horizontal semi-Lagrangian,
// viscosity and consistent-wind kernels are in ffsl_horizontal_kernels.hpp.
#pragma once

#include <Kokkos_Core.hpp>

#include "support/device_libm.hpp"
#include "applications/gungho_model/ffsl.hpp"
#include "applications/gungho_model/split_combine_w2_field_kernels.hpp"
#include "infrastructure/constants.hpp"
#include "infrastructure/kernel.hpp"
#include "science/gungho/idealised.hpp"

namespace gungho_model::ffsl_k {

using lfric::r_def;
namespace psy = lfric::psy;
using psy::ANY_DISCONTINUOUS_SPACE;
using psy::ANY_SPACE;
using psy::CELL_COLUMN;
using psy::DOF;
using psy::GH_EVALUATOR;
using psy::GH_BASIS;
using psy::GH_INC;
using psy::GH_INTEGER;
using psy::GH_LOGICAL;
using psy::GH_READ;
using psy::GH_READINC;
using psy::GH_READWRITE;
using psy::GH_REAL;
using psy::GH_WRITE;
using psy::W2;
using psy::W2H;
using psy::W2V;
using psy::W3;
using psy::Wtheta;
using psy::field;
using psy::field_vector;
using psy::scalar;

// The vertical dofs of a lowest-order W2: the faces below and above a layer.
inline constexpr int B = 4, T = 5;

inline constexpr r_def EPS_R_TRAN = 2.220446049250313e-16;  // epsilon(1.0_r_tran)

// ============================================================================
// Support routines the kernels share (subgrid_*_support_mod)
// ============================================================================

// Port of fourth_precompute_height: weights giving the value at a cell edge
// from the cumulative mass of four neighbouring cells.
LFRIC_KERNEL void fourth_precompute_height(r_def& dl_dz_1, r_def& dl_dz_2, r_def& dl_dz_3, r_def& dl_dz_4,
                                                     const r_def dz[4], const int edge_to_do) {
  r_def sum = 0.0;
  for (int i = 0; i < 4; ++i) sum = sum + dz[i];
  const r_def inv_sum_dz = 1.0 / sum;
  r_def z[5];
  z[0] = 0.0;
  for (int i = 1; i <= 4; ++i) z[i] = z[i - 1] + dz[i - 1] * inv_sum_dz;
  const r_def e = z[edge_to_do];
  const r_def e2 = e * e, e3 = e * e * e;
  dl_dz_1 = inv_sum_dz *
            (4.0 * e3 - 3.0 * (z[2] + z[3] + z[4]) * e2 + 2.0 * (z[3] * z[4] + z[2] * z[3] + z[2] * z[4]) * e -
             z[2] * z[3] * z[4]) /
            ((z[1]) * (z[1] - z[2]) * (z[1] - z[3]) * (z[1] - z[4]));
  dl_dz_2 = inv_sum_dz *
            (4.0 * e3 - 3.0 * (z[1] + z[3] + z[4]) * e2 + 2.0 * (z[3] * z[4] + z[1] * z[3] + z[1] * z[4]) * e -
             z[1] * z[3] * z[4]) /
            ((z[2]) * (z[2] - z[1]) * (z[2] - z[3]) * (z[2] - z[4]));
  dl_dz_3 = inv_sum_dz *
            (4.0 * e3 - 3.0 * (z[1] + z[2] + z[4]) * e2 + 2.0 * (z[2] * z[4] + z[1] * z[2] + z[1] * z[4]) * e -
             z[1] * z[2] * z[4]) /
            ((z[3]) * (z[3] - z[1]) * (z[3] - z[2]) * (z[3] - z[4]));
  dl_dz_4 = inv_sum_dz *
            (4.0 * e3 - 3.0 * (z[1] + z[2] + z[3]) * e2 + 2.0 * (z[2] * z[3] + z[1] * z[2] + z[1] * z[3]) * e -
             z[1] * z[2] * z[3]) /
            ((z[4]) * (z[4] - z[1]) * (z[4] - z[2]) * (z[4] - z[3]));
}

// Port of third_precompute_height.
LFRIC_KERNEL void third_precompute_height(r_def& a1, r_def& a2, r_def& a3, r_def& b1, r_def& b2, r_def& b3,
                                                    const r_def dz[3], const int cell_to_do) {
  r_def sum = 0.0;
  for (int i = 0; i < 3; ++i) sum = sum + dz[i];
  const r_def inv_sum_dz = 1.0 / sum;
  r_def z[4];
  z[0] = 0.0;
  for (int i = 1; i <= 3; ++i) z[i] = z[i - 1] + dz[i - 1] * inv_sum_dz;
  const auto w = [&](const r_def e, const int i, const int j, const int l) {
    return inv_sum_dz * (3.0 * (e * e) - 2.0 * (z[j] + z[l]) * e + z[j] * z[l]) /
           ((z[i]) * (z[i] - z[j]) * (z[i] - z[l]));
  };
  r_def e = z[cell_to_do - 1];
  b1 = w(e, 1, 2, 3);
  b2 = w(e, 2, 1, 3);
  b3 = w(e, 3, 1, 2);
  e = z[cell_to_do];
  a1 = w(e, 1, 2, 3);
  a2 = w(e, 2, 1, 3);
  a3 = w(e, 3, 1, 2);
}

// Port of monotonic_edge for order 1 (three cells: field[k][0..2]).
LFRIC_KERNEL void monotonic_edge_1(const r_def f[3], const int monotone, const r_def min_val, r_def& el,
                                             r_def& er) {
  switch (monotone) {
    case 5:  // relaxed
    case 4:  // strict
      el = psy::min(psy::max(f[0], f[1]), psy::max(el, psy::min(f[0], f[1])));
      er = psy::min(psy::max(f[1], f[2]), psy::max(er, psy::min(f[1], f[2])));
      break;
    case 6:  // positive
      el = psy::max(el, 0.0);
      er = psy::max(er, 0.0);
      break;
    case 7: {  // qm_pos
      const r_def t1 = 0.5 - psy::copysign(0.5, (f[1] - f[0]) * (f[1] - f[2]));
      el = t1 * el + (1.0 - t1) * psy::max(psy::min(f[0], f[1]), psy::min(el, psy::max(f[0], f[1])));
      er = t1 * er + (1.0 - t1) * psy::max(psy::min(f[1], f[2]), psy::min(er, psy::max(f[1], f[2])));
      el = psy::max(el, min_val);
      er = psy::max(er, min_val);
      break;
    }
    default: break;
  }
}

// Port of subgrid_quadratic_recon for one point: the mean of the parabola
// through (el, fc, er) over the fraction dep of the cell.
LFRIC_KERNEL r_def subgrid_quadratic_recon(const r_def dep, const r_def fc, const r_def el, const r_def er,
                                                     const int monotone) {
  r_def cm = 0, cc = 0, cp = 0;
  const r_def dep2 = dep * dep;
  switch (monotone) {
    case 1:  // none
      cp = 1.0 - 2.0 * dep + dep2;
      cc = 3.0 * dep - 2.0 * dep2;
      cm = -dep + dep2;
      break;
    case 6: {  // positive
      const r_def a1 = -4.0 * el - 2.0 * er + 6.0 * fc;
      const r_def a2 = 3.0 * el + 3.0 * er - 6.0 * fc;
      r_def tau = 0.5 + psy::copysign(0.5, (2.0 * el + er - 3.0 * fc) * (el + 2.0 * er - 3.0 * fc));
      const r_def sigma = 0.5 + psy::copysign(0.5, a2 * (4.0 * el * a2 - a1 * a1));
      tau = tau * (1 - sigma);
      cp = (1.0 - tau) * (1.0 - 2.0 * dep + dep2);
      cc = (1.0 - tau) * (3.0 * dep - 2.0 * dep2) + tau;
      cm = (1.0 - tau) * (-dep + dep2);
      break;
    }
    case 4: {  // strict
      const r_def tau = 0.5 + psy::copysign(0.5, (2.0 * el + er - 3.0 * fc) * (el + 2.0 * er - 3.0 * fc));
      cm = (1.0 - tau) * (-dep + dep2);
      cc = tau + (1.0 - tau) * (3.0 * dep - 2.0 * dep2);
      cp = (1.0 - tau) * (1.0 - 2.0 * dep + dep2);
      break;
    }
    case 5:  // relaxed
    case 7: {
      const r_def tau = 0.5 + psy::copysign(0.5, (2.0 * el + er - 3.0 * fc) * (el + 2.0 * er - 3.0 * fc));
      const r_def sigma = 0.5 + psy::copysign(0.5, (fc - er) * (fc - el));
      const r_def upsilon = 0.5 + psy::copysign(0.5, psy::abs(fc - el) - psy::abs(fc - er));
      const r_def ts = tau * sigma;
      const r_def tr = tau * (1.0 - sigma) * upsilon;
      const r_def tl = tau * (1.0 - sigma) * (1.0 - upsilon);
      cp = (1.0 - ts) * (1.0 - tl) * (1.0 - 2.0 * (1.0 - tr) * dep + (1.0 - 2 * tr) * dep2);
      cc = ts + (1.0 - ts) * (3.0 * tl + 3.0 * (1.0 - 2 * tl) * (1.0 - tr) * dep + (3 * tl + 3 * tr - 2) * dep2);
      cm = (1.0 - ts) * (1.0 - tr) * (-2.0 * tl + (4 * tl - 1.0) * dep + (1.0 - 2 * tl) * dep2);
      break;
    }
    default: break;
  }
  return cm * el + cc * fc + cp * er;
}

// ============================================================================
// Geometry
// ============================================================================

// sci_get_dz_w3_kernel: the depth of each cell, from the heights of its faces.
struct get_dz_w3_kernel {
  static constexpr const char* name = "get_dz_w3";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, W3),   // dz
                                              field(GH_REAL, GH_READ, W2));   // height
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& dz, const psy::in<>& height) const {
    for (int k = 0; k < col.nlayers; ++k) dz(0, k) = height(T, k) - height(B, k);
  }
};

// ffsl_fourth_dldz_kernel: weights for the fourth-order vertical edge values.
struct ffsl_fourth_dldz_kernel {
  static constexpr const char* name = "ffsl_fourth_dldz";
  static constexpr auto meta_args = psy::args(field_vector<4>(GH_REAL, GH_WRITE, W2V),  // dl_dz
                                              field(GH_REAL, GH_READ, W3));              // dz
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out_vector<4>& dl_dz, const psy::in<>& dz) const {
    const int nlayers = col.nlayers;
    const auto at = [&](const int k, const int first, const int edge) {
      const r_def d[4] = {dz(0, first), dz(0, first + 1), dz(0, first + 2), dz(0, first + 3)};
      fourth_precompute_height(dl_dz(0, 0, k), dl_dz(1, 0, k), dl_dz(2, 0, k), dl_dz(3, 0, k), d, edge);
    };
    at(0, 0, 0);
    at(1, 0, 1);
    for (int k = 2; k <= nlayers - 2; ++k) at(k, k - 2, 2);
    at(nlayers - 1, nlayers - 4, 3);
    at(nlayers, nlayers - 4, 4);
  }
};

// ffsl_third_dldz_kernel: weights for the third-order (Nirvana) vertical edge values.
struct ffsl_third_dldz_kernel {
  static constexpr const char* name = "ffsl_third_dldz";
  static constexpr auto meta_args = psy::args(field_vector<3>(GH_REAL, GH_WRITE, W3),  // dla_dz
                                              field_vector<3>(GH_REAL, GH_WRITE, W3),  // dlb_dz
                                              field(GH_REAL, GH_READ, W3));             // dz
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out_vector<3>& dla_dz,
                               const psy::out_vector<3>& dlb_dz, const psy::in<>& dz) const {
    const int nlayers = col.nlayers;
    const auto at = [&](const int k, const int first, const int which) {
      const r_def d[3] = {dz(0, first), dz(0, first + 1), dz(0, first + 2)};
      third_precompute_height(dla_dz(0, 0, k), dla_dz(1, 0, k), dla_dz(2, 0, k), dlb_dz(0, 0, k), dlb_dz(1, 0, k),
                              dlb_dz(2, 0, k), d, which);
    };
    at(0, 0, 1);
    for (int k = 1; k <= nlayers - 2; ++k) at(k, k - 1, 2);
    at(nlayers - 1, nlayers - 3, 3);
  }
};

// ============================================================================
// Vertical FFSL
// ============================================================================

// vert_dep_dist_ffsl_kernel: in each column, how many cells (and what
// fraction of the next) the flux through each level empties, and the part of
// the flux in that fraction.
struct vert_dep_dist_ffsl_kernel {
  static constexpr const char* name = "vert_dep_dist_ffsl";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, W2V),   // dep_dist
                                              field(GH_REAL, GH_WRITE, W2V),   // frac_wind
                                              field(GH_REAL, GH_READ, W2V),    // wind
                                              field(GH_REAL, GH_READ, W3));    // detj
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& dep_dist, const psy::out<>& frac_wind,
                               const psy::in<>& wind, const psy::in<>& detj) const {
    const int nlayers = col.nlayers;
    frac_wind(0, 0) = 0.0;
    dep_dist(0, 0) = 0.0;
    for (int k = 1; k <= nlayers - 1; ++k) {
      const r_def flux_face_k = wind(0, k);
      int max_num_cells, offset, sign_flux;
      if (flux_face_k >= 0.0) {
        max_num_cells = k;
        offset = 0;
        sign_flux = 1;
      } else {
        max_num_cells = nlayers - k;
        offset = -1;
        sign_flux = -1;
      }
      int num_int_cells = 0;
      r_def running_flux_k = 0.0;
      for (int j = 1; j <= max_num_cells; ++j) {
        const int cell_idx = k - sign_flux * j + offset;
        if (running_flux_k + detj(0, cell_idx) > psy::abs(flux_face_k)) break;
        running_flux_k = running_flux_k + detj(0, cell_idx);
        num_int_cells = num_int_cells + 1;
      }
      const r_def frac_flux_face_k = sign_flux * (psy::abs(flux_face_k) - running_flux_k);
      int cell_idx = k - sign_flux * (num_int_cells + 1) + offset;
      cell_idx = psy::min(psy::max(cell_idx, 0), nlayers - 1);
      const r_def frac_dep_dist = frac_flux_face_k / detj(0, cell_idx);
      dep_dist(0, k) = static_cast<r_def>(sign_flux * num_int_cells) + frac_dep_dist;
      const int rounding_factor = 1 - (psy::abs(static_cast<int>(dep_dist(0, k))) - num_int_cells);
      frac_wind(0, k) = frac_flux_face_k * rounding_factor;
    }
    frac_wind(0, nlayers) = 0.0;
    dep_dist(0, nlayers) = 0.0;
  }
};

// ffsl_flux_z_ppm_kernel: the vertical flux by piecewise parabolic
// reconstruction (fourth-order edge values).
struct ffsl_flux_z_ppm_kernel {
  static constexpr const char* name = "ffsl_flux_z_ppm";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, W2V),           // flux
                                              field(GH_REAL, GH_READ, W2V),            // frac_wind
                                              field(GH_REAL, GH_READ, W2V),            // dep_dist
                                              field(GH_REAL, GH_READ, W3),             // field
                                              field_vector<4>(GH_REAL, GH_READ, W2V),  // dl_dz
                                              field(GH_REAL, GH_READ, W3),             // dz
                                              field(GH_REAL, GH_READ, W3),             // detj
                                              scalar(GH_REAL, GH_READ),                // dt
                                              scalar(GH_INTEGER, GH_READ),             // monotone
                                              scalar(GH_REAL, GH_READ),                // min_val
                                              scalar(GH_LOGICAL, GH_READ));            // log_space
  static constexpr auto operates_on = CELL_COLUMN;
  static constexpr int max_layers = lfric::max_column_layers;
  static constexpr std::size_t column_scratch_bytes(const int levels) {
    return 2 * lfric::column_array_bytes<r_def>(levels);
  }
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& flux, const psy::in<>& frac_wind,
                               const psy::in<>& dep_dist, const psy::in<>& field, const psy::in_vector<4>& dl_dz,
                               const psy::in<>& dz, const psy::in<>& detj, const r_def dt, const int monotone,
                               const r_def min_val, const bool log_space) const {
    const int nlayers = col.nlayers;
    const r_def inv_dt = 1.0 / dt;
    // fourth_order_vertical_edge
    LFRIC_COLUMN_SCRATCH(col);
    LFRIC_COLUMN_ARRAY(r_def, mass, column_levels);
    LFRIC_COLUMN_ARRAY(r_def, edge, column_levels);
    for (int k = 0; k < nlayers; ++k) {
      const r_def fk = log_space ? psy::log(psy::max(psy::abs(field(0, k)), r_def(EPS_R_TRAN))) : field(0, k);
      mass[k] = fk * dz(0, k);
    }
    // cmass(k, j): cumulative sums of four masses starting at first(k)
    for (int k = 0; k <= nlayers; ++k) {
      int first;
      if (k == 0) first = 0;
      else if (k == 1) first = 0;
      else if (k <= nlayers - 2) first = k - 2;
      else if (k == nlayers - 1) first = k - 3;
      else first = k - 4;
      // (Fortran: k = 0 starts at mass(1); k = 1 at mass(1); interior at mass(k-1); k = nlayers-1 at
      // mass(k-2); k = nlayers at mass(k-3), all 1-based.)
      const r_def c1 = mass[first];
      const r_def c2 = c1 + mass[first + 1];
      const r_def c3 = c2 + mass[first + 2];
      const r_def c4 = c3 + mass[first + 3];
      edge[k] = c1 * dl_dz(0, 0, k) + c2 * dl_dz(1, 0, k) + c3 * dl_dz(2, 0, k) + c4 * dl_dz(3, 0, k);
      if (log_space) edge[k] = psy::exp(edge[k]);
    }
    for (int k = 0; k <= nlayers; ++k) flux(0, k) = 0.0;
    for (int k = 1; k <= nlayers - 1; ++k) {
      const r_def displacement = dep_dist(0, k);
      const r_def frac_dist = psy::abs(displacement - static_cast<r_def>(static_cast<int>(displacement)));
      const int sgn = static_cast<int>(psy::copysign(1.0, displacement));
      const int dep_cell = k - static_cast<int>(displacement) + (1 - sgn) / 2 - 1;
      r_def fl3[3];
      fl3[1] = field(0, dep_cell);
      if (monotone == 1 || monotone == 6) {
        fl3[0] = fl3[1];
        fl3[2] = fl3[1];
      } else {
        const int l = psy::min(psy::max(dep_cell - sgn, 0), nlayers - 1);
        const int r = psy::min(psy::max(dep_cell + sgn, 0), nlayers - 1);
        fl3[0] = field(0, l);
        fl3[2] = field(0, r);
      }
      r_def el = edge[dep_cell + (1 - sgn) / 2];
      r_def er = edge[dep_cell + 1 - (1 - sgn) / 2];
      monotonic_edge_1(fl3, monotone, min_val, el, er);
      const r_def reconstruction = subgrid_quadratic_recon(frac_dist, fl3[1], el, er, monotone);
      const int lowest = psy::min(dep_cell + 1, k) + 1, highest = psy::max(dep_cell, k);
      r_def sum = 0.0;
      for (int j = lowest; j <= highest; ++j) sum = sum + field(0, j - 1) * detj(0, j - 1);
      flux(0, k) = inv_dt * (frac_wind(0, k) * reconstruction + sgn * sum);
    }
  }
};

// ffsl_flux_z_nirvana_kernel: the vertical flux by Nirvana (third-order) reconstruction. The monotone limiter
// applies from layer monotone_above (one-based, of the nlayers-1 interior faces) up; below it the edges are left
// alone and the reconstruction is unlimited (wind_mono_top).
struct ffsl_flux_z_nirvana_kernel {
  static constexpr const char* name = "ffsl_flux_z_nirvana";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, W2V),           // flux
                                              field(GH_REAL, GH_READ, W2V),            // frac_wind
                                              field(GH_REAL, GH_READ, W2V),            // dep_dist
                                              field(GH_REAL, GH_READ, W3),             // field
                                              field_vector<3>(GH_REAL, GH_READ, W3),   // dla_dz
                                              field_vector<3>(GH_REAL, GH_READ, W3),   // dlb_dz
                                              field(GH_REAL, GH_READ, W3),             // dz
                                              field(GH_REAL, GH_READ, W3),             // detj
                                              scalar(GH_REAL, GH_READ),                // dt
                                              scalar(GH_INTEGER, GH_READ),             // monotone
                                              scalar(GH_REAL, GH_READ),                // min_val
                                              scalar(GH_LOGICAL, GH_READ),             // log_space
                                              scalar(GH_INTEGER, GH_READ));            // monotone_above
  static constexpr auto operates_on = CELL_COLUMN;
  static constexpr int max_layers = lfric::max_column_layers;
  static constexpr std::size_t column_scratch_bytes(const int levels) {
    return 3 * lfric::column_array_bytes<r_def>(levels);
  }
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& flux, const psy::in<>& frac_wind,
                               const psy::in<>& dep_dist, const psy::in<>& field, const psy::in_vector<3>& dla_dz,
                               const psy::in_vector<3>& dlb_dz, const psy::in<>& dz, const psy::in<>& detj,
                               const r_def dt, const int monotone, const r_def min_val, const bool log_space,
                               const int monotone_above) const {
    const int nlayers = col.nlayers;
    const r_def inv_dt = 1.0 / dt;
    LFRIC_COLUMN_SCRATCH(col);
    LFRIC_COLUMN_ARRAY(r_def, mass, column_levels);
    LFRIC_COLUMN_ARRAY(r_def, above, column_levels);
    LFRIC_COLUMN_ARRAY(r_def, below, column_levels);
    for (int k = 0; k < nlayers; ++k) {
      const r_def fk = log_space ? psy::log(psy::max(psy::abs(field(0, k)), r_def(EPS_R_TRAN))) : field(0, k);
      mass[k] = fk * dz(0, k);
    }
    for (int k = 0; k < nlayers; ++k) {
      const int first = k == 0 ? 0 : (k <= nlayers - 2 ? k - 1 : nlayers - 3);
      const r_def c1 = mass[first], c2 = c1 + mass[first + 1], c3 = c2 + mass[first + 2];
      above[k] = c1 * dla_dz(0, 0, k) + c2 * dla_dz(1, 0, k) + c3 * dla_dz(2, 0, k);
      below[k] = c1 * dlb_dz(0, 0, k) + c2 * dlb_dz(1, 0, k) + c3 * dlb_dz(2, 0, k);
      if (log_space) {
        above[k] = psy::exp(above[k]);
        below[k] = psy::exp(below[k]);
      }
    }
    for (int k = 0; k <= nlayers; ++k) flux(0, k) = 0.0;
    for (int k = 1; k <= nlayers - 1; ++k) {
      const r_def displacement = dep_dist(0, k);
      const r_def frac_dist = psy::abs(displacement - static_cast<r_def>(static_cast<int>(displacement)));
      const int sgn = static_cast<int>(psy::copysign(1.0, displacement));
      const int sign_offset = (1 - sgn) / 2;
      const int dep_cell = k - static_cast<int>(displacement) + sign_offset - 1;
      r_def f3[3];
      f3[1] = field(0, dep_cell);
      if (monotone == 1 || monotone == 6) {
        f3[0] = f3[1];
        f3[2] = f3[1];
      } else {
        f3[0] = field(0, psy::min(psy::max(dep_cell - sgn, 0), nlayers - 1));
        f3[2] = field(0, psy::min(psy::max(dep_cell + sgn, 0), nlayers - 1));
      }
      r_def el = sign_offset * above[dep_cell] + (1 - sign_offset) * below[dep_cell];
      r_def er = (1 - sign_offset) * above[dep_cell] + sign_offset * below[dep_cell];
      // monotonic_edge(..., bottom_layer = monotone_above, ...): faces k >= monotone_above
      if (k >= monotone_above) monotonic_edge_1(f3, monotone, min_val, el, er);
      // subgrid_quadratic_recon, called for the faces below monotone_above without monotonicity when the scheme
      // is monotone and monotone_above > 1
      const int recon_monotone = (monotone != 1 && monotone_above > 1 && k < monotone_above) ? 1 : monotone;
      const r_def reconstruction = subgrid_quadratic_recon(frac_dist, f3[1], el, er, recon_monotone);
      const int lowest = psy::min(dep_cell + 1, k) + 1, highest = psy::max(dep_cell, k);
      r_def sum = 0.0;
      for (int j = lowest; j <= highest; ++j) sum = sum + field(0, j - 1) * detj(0, j - 1);
      flux(0, k) = inv_dt * (frac_wind(0, k) * reconstruction + sgn * sum);
    }
  }
};

// ffsl_flux_z_constant_kernel: first-order vertical FFSL.
struct ffsl_flux_z_constant_kernel {
  static constexpr const char* name = "ffsl_flux_z_constant";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, W2V),   // flux
                                              field(GH_REAL, GH_READ, W2V),    // frac_wind
                                              field(GH_REAL, GH_READ, W2V),    // dep_dist
                                              field(GH_REAL, GH_READ, W3),     // field
                                              field(GH_REAL, GH_READ, W3),     // detj
                                              scalar(GH_REAL, GH_READ));       // dt
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& flux, const psy::in<>& frac_wind,
                               const psy::in<>& dep_dist, const psy::in<>& field, const psy::in<>& detj,
                               const r_def dt) const {
    const int nlayers = col.nlayers;
    flux(0, 0) = 0.0;
    for (int k = 1; k <= nlayers - 1; ++k) {
      const r_def displacement = dep_dist(0, k);
      const int int_displacement = static_cast<int>(displacement);
      const int sign_displacement = static_cast<int>(psy::copysign(1.0, displacement));
      const int sign_offset = (1 - sign_displacement) / 2;
      const int dep_cell_idx = k - int_displacement + sign_offset - 1;
      r_def mass_whole_cells = 0.0;
      const int lowest = dep_cell_idx + 1 < k ? dep_cell_idx + 1 : k;
      const int highest = (dep_cell_idx > k ? dep_cell_idx : k) - 1;
      for (int i = lowest; i <= highest; ++i) mass_whole_cells = mass_whole_cells + field(0, i) * detj(0, i);
      flux(0, k) = (frac_wind(0, k) * field(0, dep_cell_idx) + psy::copysign(1.0, displacement) * mass_whole_cells) / dt;
    }
    flux(0, nlayers) = 0.0;
  }
};

// ============================================================================
// Finite-volume differences and divergences
// ============================================================================

// fv_difference_z_kernel: the net vertical flux out of each cell.
struct fv_difference_z_kernel {
  static constexpr const char* name = "fv_difference_z";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, W3),   // difference
                                              field(GH_REAL, GH_READ, W2V));  // flux
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& difference, const psy::in<>& flux) const {
    for (int k = 0; k < col.nlayers; ++k) difference(0, k) = flux(0, k + 1) - flux(0, k);
  }
};

// fv_difference_2d_kernel: the net horizontal flux out of each cell.
struct fv_difference_2d_kernel {
  static constexpr const char* name = "fv_difference_2d";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, W3),   // difference
                                              field(GH_REAL, GH_READ, W2H));  // flux
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& difference, const psy::in<>& flux) const {
    for (int k = 0; k < col.nlayers; ++k)
      difference(0, k) = flux(face_E, k) - flux(face_W, k) + flux(face_S, k) - flux(face_N, k);
  }
};

// fv_difference_3d_kernel: the net flux out of each cell through all six faces.
struct fv_difference_3d_kernel {
  static constexpr const char* name = "fv_difference_3d";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, W3),  // difference
                                              field(GH_REAL, GH_READ, W2));  // mass_flux
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& difference, const psy::in<>& flux) const {
    constexpr int face_B = 4;
    for (int k = 0; k < col.nlayers; ++k)
      difference(0, k) = flux(face_E, k) - flux(face_W, k) + flux(face_S, k) - flux(face_N, k) +
                         flux(face_B, k + 1) - flux(face_B, k);
  }
};

// fv_difference_x_kernel: the net flux out of each cell along x.
struct fv_difference_x_kernel {
  static constexpr const char* name = "fv_difference_x";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, W3),   // difference
                                              field(GH_REAL, GH_READ, W2H));  // flux
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& difference, const psy::in<>& flux) const {
    for (int k = 0; k < col.nlayers; ++k) difference(0, k) = flux(face_E, k) - flux(face_W, k);
  }
};

// fv_difference_y_kernel: the net flux out of each cell along y.
struct fv_difference_y_kernel {
  static constexpr const char* name = "fv_difference_y";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, W3),   // difference
                                              field(GH_REAL, GH_READ, W2H));  // flux
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& difference, const psy::in<>& flux) const {
    for (int k = 0; k < col.nlayers; ++k) difference(0, k) = flux(face_S, k) - flux(face_N, k);
  }
};

// fv_divergence_z_kernel: the vertical divergence of a W2V flux.
struct fv_divergence_z_kernel {
  static constexpr const char* name = "fv_divergence_z";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, W3),    // difference
                                              field(GH_REAL, GH_READ, W2V),    // flux
                                              field(GH_REAL, GH_READ, W3));    // detj_w3
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& difference, const psy::in<>& flux,
                               const psy::in<>& detj_w3) const {
    for (int k = 0; k < col.nlayers; ++k) difference(0, k) = (flux(0, k + 1) - flux(0, k)) / detj_w3(0, k);
  }
};

// fv_divergence_3d_kernel: the divergence of a W2 flux.
struct fv_divergence_3d_kernel {
  static constexpr const char* name = "fv_divergence_3d";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, W3),   // difference
                                              field(GH_REAL, GH_READ, W2),    // flux
                                              field(GH_REAL, GH_READ, W3));   // detj_w3
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& difference, const psy::in<>& flux,
                               const psy::in<>& detj_w3) const {
    for (int k = 0; k < col.nlayers; ++k)
      difference(0, k) = (flux(face_E, k) - flux(face_W, k) + flux(face_S, k) - flux(face_N, k) + flux(B, k + 1) -
                          flux(B, k)) /
                         detj_w3(0, k);
  }
};

// ============================================================================
// Updates of a field from fluxes (DOF kernels)
// ============================================================================

// swift_inner_update_kernel: field_np1 = (field_n m_n - dt inc) / m_np1.
struct swift_inner_update_kernel {
  static constexpr const char* name = "swift_inner_update";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, ANY_SPACE(1)),  // field_np1
                                              field(GH_REAL, GH_READ, ANY_SPACE(1)),   // field_n
                                              field(GH_REAL, GH_READ, ANY_SPACE(1)),   // dry_mass_np1
                                              field(GH_REAL, GH_READ, ANY_SPACE(1)),   // dry_mass_n
                                              field(GH_REAL, GH_READ, ANY_SPACE(1)),   // increment_x
                                              scalar(GH_REAL, GH_READ));               // dt
  static constexpr auto operates_on = DOF;
  LFRIC_KERNEL void operator()(r_def& field_np1, const r_def& field_n, const r_def& dry_mass_np1,
                               const r_def& dry_mass_n, const r_def& increment_x, const r_def dt) const {
    field_np1 = (field_n * dry_mass_n - dt * increment_x) / dry_mass_np1;
  }
};

// swift_outer_update_kernel.
struct swift_outer_update_kernel {
  static constexpr const char* name = "swift_outer_update";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, ANY_SPACE(1)),  // field_np1
                                              field(GH_REAL, GH_READ, ANY_SPACE(1)),   // field_x
                                              field(GH_REAL, GH_READ, ANY_SPACE(1)),   // dry_mass_x
                                              field(GH_REAL, GH_READ, ANY_SPACE(1)),   // field_y
                                              field(GH_REAL, GH_READ, ANY_SPACE(1)),   // dry_mass_y
                                              scalar(GH_REAL, GH_READ),                // dt
                                              field(GH_REAL, GH_READ, ANY_SPACE(1)),   // increment_x
                                              field(GH_REAL, GH_READ, ANY_SPACE(1)),   // increment_y
                                              field(GH_REAL, GH_READ, ANY_SPACE(1)));  // dry_mass_np1
  static constexpr auto operates_on = DOF;
  LFRIC_KERNEL void operator()(r_def& field_np1, const r_def& field_x, const r_def& dry_mass_x, const r_def& field_y,
                               const r_def& dry_mass_y, const r_def dt, const r_def& increment_x,
                               const r_def& increment_y, const r_def& dry_mass_np1) const {
    field_np1 = (-0.5 * dt * increment_x - 0.5 * dt * increment_y + 0.5 * field_x * dry_mass_x +
                 0.5 * field_y * dry_mass_y) /
                dry_mass_np1;
  }
};

// ffsl_advective_increment_kernel: the increment of the advective form,
// from the advected unity.
struct ffsl_advective_increment_kernel {
  static constexpr const char* name = "ffsl_advective_increment";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_READWRITE, ANY_SPACE(1)),  // increment
                                              field(GH_REAL, GH_READ, ANY_SPACE(1)),       // field
                                              scalar(GH_REAL, GH_READ),                    // one_over_dt
                                              field(GH_REAL, GH_READ, ANY_SPACE(1)));      // adv_one
  static constexpr auto operates_on = DOF;
  LFRIC_KERNEL void operator()(r_def& increment, const r_def& field, const r_def one_over_dt,
                               const r_def& adv_one) const {
    increment = (increment + (adv_one - 1.0) * field * one_over_dt) / adv_one;
  }
};

// theta_moist_source_kernel: theta scaled by the effect of the moist heat
// capacities on the divergence of the transporting wind. The constants of
// the water species (module constants in the Fortran) are members.
struct theta_moist_source_kernel {
  static constexpr const char* name = "theta_moist_source";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_READWRITE, Wtheta),  // theta
                                              field(GH_REAL, GH_READ, Wtheta),       // div_u
                                              field(GH_REAL, GH_READ, Wtheta),       // mr_v
                                              field(GH_REAL, GH_READ, Wtheta),       // mr_cl
                                              field(GH_REAL, GH_READ, Wtheta),       // mr_r
                                              field(GH_REAL, GH_READ, Wtheta),       // mr_ci
                                              field(GH_REAL, GH_READ, Wtheta),       // mr_s
                                              field(GH_REAL, GH_READ, Wtheta),       // mr_g
                                              scalar(GH_REAL, GH_READ),              // dt
                                              scalar(GH_REAL, GH_READ),              // cpd
                                              scalar(GH_REAL, GH_READ));             // Rd
  static constexpr auto operates_on = DOF;
  r_def Rv, cpv, cl, ci;
  LFRIC_KERNEL void operator()(r_def& theta, const r_def& div_u, const r_def& mr_v, const r_def& mr_cl,
                               const r_def& mr_r, const r_def& mr_ci, const r_def& mr_s, const r_def& mr_g,
                               const r_def dt, const r_def cpd, const r_def Rd) const {
    constexpr r_def EPS = 2.220446049250313e-16;  // epsilon(1.0_r_def)
    const r_def Rm = Rd + mr_v * Rv;
    const r_def cvd = cpd - Rd;
    const r_def cvv = cpv - Rv;
    const r_def cvm = cvd + mr_v * cvv + (mr_cl + mr_r) * cl + (mr_s + mr_g + mr_ci) * ci;
    const r_def cpm = cvm + Rm;
    const r_def source_term = div_u * (Rm - Rd * (cpm / cpd)) / cvm;
    theta = theta * (1.0 - 0.5 * dt * source_term) / psy::max(1.0 + 0.5 * dt * source_term, EPS);
  }
};

// ============================================================================
// The shifted mesh (sci_*_kernel in inter_mesh)
// ============================================================================

// sci_shift_mass_w3_kernel: the mass of each shifted cell, half of each prime
// cell it overlaps.
struct shift_mass_w3_kernel {
  static constexpr const char* name = "shift_mass_w3";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(3)),  // mass_shifted
                                              field(GH_REAL, GH_READ, W3));                           // mass_prime
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& mass_shifted,
                               const psy::in<>& mass_prime) const {
    const int nl_sh = col.nlayers;
    mass_shifted(0, 0) = 0.5 * mass_prime(0, 0);
    for (int k = 1; k <= nl_sh - 2; ++k) mass_shifted(0, k) = 0.5 * (mass_prime(0, k) + mass_prime(0, k - 1));
    mass_shifted(0, nl_sh - 1) = 0.5 * mass_prime(0, nl_sh - 2);
  }
};

// sci_consist_w2v_to_sh_w2v_kernel: a prime-mesh vertical flux on the
// shifted mesh's horizontal faces.
struct consist_w2v_to_sh_w2v_kernel {
  static constexpr const char* name = "consist_w2v_to_sh_w2v";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(2)),  // sh
                                              field(GH_REAL, GH_READ, W2V));                          // prime
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& sh, const psy::in<>& prime) const {
    const int nl_sh = col.nlayers;
    for (int k = 1; k <= nl_sh - 1; ++k) sh(0, k) = 0.5 * (prime(0, k - 1) + prime(0, k));
    sh(0, 0) = prime(0, 0);
    sh(1, nl_sh - 1) = prime(1, nl_sh - 2);
  }
};

// sci_extract_uv_kernel: a W2 field's values on the vertical faces this cell computes (its face selectors) copied
// to a W2H field.
struct extract_uv_kernel {
  static constexpr const char* name = "extract_uv";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(2)),     // h_wind
                                              field(GH_REAL, GH_READ, W2),                              // u_wind
                                              field(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),   // selector_ew
                                              field(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(3)));  // selector_ns
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& h_wind, const psy::in<>& u_wind,
                               const psy::in<int>& face_selector_ew, const psy::in<int>& face_selector_ns) const {
    const int ew = face_selector_ew(0, 0), ns = face_selector_ns(0, 0);
    for (int j = 1; j <= Kokkos::abs(ew) + Kokkos::abs(ns); ++j) {
      const int df = face_from_face_selector(j, ew, ns);
      for (int k = 0; k < col.nlayers; ++k) h_wind(df, k) = u_wind(df, k);
    }
  }
};

// sci_consist_w2h_to_sh_w2h_kernel: a prime-mesh horizontal flux on the shifted
// mesh's vertical faces, on the faces the face selectors give this cell.
struct consist_w2h_to_sh_w2h_kernel {
  static constexpr const char* name = "consist_w2h_to_sh_w2h";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(2)),  // sh
                                              field(GH_REAL, GH_READ, W2H),                           // prime
                                              field(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),  // selector_ew
                                              field(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(3)));  // selector_ns
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& sh, const psy::in<>& prime,
                               const psy::in<int>& face_selector_ew, const psy::in<int>& face_selector_ns) const {
    const int nl_sh = col.nlayers;
    const int ew = face_selector_ew(0, 0), ns = face_selector_ns(0, 0);
    for (int j = 1; j <= psy::abs(ew) + psy::abs(ns); ++j) {
      const int df = face_from_face_selector(j, ew, ns);
      sh(df, 0) = 0.5 * prime(df, 0);
      for (int k = 1; k <= nl_sh - 2; ++k) sh(df, k) = 0.5 * prime(df, k - 1) + 0.5 * prime(df, k);
      sh(df, nl_sh - 1) = 0.5 * prime(df, nl_sh - 2);
    }
  }
};

// sci_consist_w2_to_sh_w2_kernel: the same for a full W2 field, whose vertical
// part follows.
struct consist_w2_to_sh_w2_kernel {
  static constexpr const char* name = "consist_w2_to_sh_w2";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(2)),  // sh
                                              field(GH_REAL, GH_READ, W2),                            // prime
                                              field(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),  // selector_ew
                                              field(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(3)));  // selector_ns
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& sh, const psy::in<>& prime,
                               const psy::in<int>& face_selector_ew, const psy::in<int>& face_selector_ns) const {
    const int nl_sh = col.nlayers;
    const int ew = face_selector_ew(0, 0), ns = face_selector_ns(0, 0);
    for (int j = 1; j <= psy::abs(ew) + psy::abs(ns); ++j) {
      const int df = face_from_face_selector(j, ew, ns);
      sh(df, 0) = 0.5 * prime(df, 0);
      for (int k = 1; k <= nl_sh - 2; ++k) sh(df, k) = 0.5 * prime(df, k - 1) + 0.5 * prime(df, k);
      sh(df, nl_sh - 1) = 0.5 * prime(df, nl_sh - 2);
    }
    for (int k = 1; k <= nl_sh - 1; ++k) sh(B, k) = 0.5 * (prime(B, k - 1) + prime(B, k));
    sh(B, 0) = prime(B, 0);
    sh(T, nl_sh - 1) = prime(T, nl_sh - 2);
  }
};

// sci_apply_w3_to_sh_w3_kernel: the prime-mesh cell field, volume weighted, on the shifted mesh's cells.
struct apply_w3_to_sh_w3_kernel {
  static constexpr const char* name = "apply_w3_to_sh_w3";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(3)),  // rhs_w3_sh
                                              field(GH_REAL, GH_READ, W3),                            // field_w3
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),    // detj_shifted
                                              field(GH_REAL, GH_READ, W3));                           // detj_prime
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& rhs_w3_sh, const psy::in<>& field_w3,
                               const psy::in<>& detj_shifted, const psy::in<>& detj_prime) const {
    const int nl_sh = col.nlayers;
    rhs_w3_sh(0, 0) = 0.5 * field_w3(0, 0) * detj_prime(0, 0) / detj_shifted(0, 0);
    for (int k = 1; k <= nl_sh - 2; ++k)
      rhs_w3_sh(0, k) = (0.5 * detj_prime(0, k) * field_w3(0, k) + 0.5 * detj_prime(0, k - 1) * field_w3(0, k - 1)) /
                        detj_shifted(0, k);
    const int k = nl_sh - 1;
    rhs_w3_sh(0, k) = 0.5 * field_w3(0, k - 1) * detj_prime(0, k - 1) / detj_shifted(0, k);
  }
};

// upwind_tracer_flux_kernel: adds the dry flux times the tracer of the cell it leaves to the tracer flux.
// (lfric_apps gungho transport/common/upwind_tracer_flux_kernel_mod.F90)
struct upwind_tracer_flux_kernel {
  static constexpr const char* name = "upwind_tracer_flux";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_INC, W2),   // tracer_flux
                                              field(GH_REAL, GH_READ, W2),  // dry_flux
                                              field(GH_REAL, GH_READ, W3));  // tracer_field
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& tracer_flux, const psy::in<>& dry_flux,
                               const psy::in<>& tracer_field) const {
    constexpr r_def sign_wind[6] = {-1.0, 1.0, 1.0, -1.0, -1.0, 1.0};
    for (int df = 0; df < tracer_flux.ndf(); ++df)
      for (int k = 0; k < col.nlayers; ++k) {
        const r_def upwind_switch = 0.5 * (1.0 + psy::copysign(1.0, sign_wind[df] * dry_flux(df, k)));
        tracer_flux(df, k) = tracer_flux(df, k) + upwind_switch * tracer_field(0, k) * dry_flux(df, k);
      }
  }
};

// flux_limiter_kernel: scales the outgoing fluxes of a cell so that it loses no more than it holds.
// (lfric_apps gungho transport/common/flux_limiter_kernel_mod.F90)
struct flux_limiter_kernel {
  static constexpr const char* name = "flux_limiter";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_READINC, W2),  // flux
                                              field(GH_REAL, GH_READ, W3),          // field
                                              field(GH_REAL, GH_READ, W3));         // volume
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& flux, const psy::in<>& field,
                               const psy::in<>& volume) const {
    constexpr r_def sign_div[6] = {-1.0, 1.0, 1.0, -1.0, -1.0, 1.0};
    const int ndf_w2 = flux.ndf();
    for (int k = 0; k < col.nlayers; ++k) {
      r_def total_outgoing = 0.0;
      for (int df = 0; df < ndf_w2; ++df) total_outgoing = total_outgoing + psy::max(0.0, sign_div[df] * flux(df, k));
      const r_def a_scaling = psy::min(1.0, field(0, k) * volume(0, k) / psy::max(total_outgoing, r_def(EPS_R_TRAN)));
      for (int df = 0; df < ndf_w2; ++df) {
        const r_def outgoing_switch = 0.5 * (1.0 - psy::copysign(1.0, sign_div[df] * flux(df, k)));
        const r_def outgoing_scaling = 1.0 - outgoing_switch + a_scaling * outgoing_switch;
        flux(df, k) = flux(df, k) * outgoing_scaling;
      }
    }
  }
};

// sci_inject_wt_to_sh_w3_kernel: theta points are the shifted mesh's cell
// centres, except at the bottom and top.
struct inject_wt_to_sh_w3_kernel {
  static constexpr const char* name = "inject_wt_to_sh_w3";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(3)),  // sh
                                              field(GH_REAL, GH_READ, Wtheta));                       // wt
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& sh, const psy::in<>& wt) const {
    const int nl_sh = col.nlayers;
    sh(0, 0) = 0.75 * wt(0, 0) + 0.25 * wt(0, 1);
    for (int k = 1; k <= nl_sh - 2; ++k) sh(0, k) = wt(0, k);
    const int k = nl_sh - 1;
    sh(0, k) = 0.25 * wt(0, k - 1) + 0.75 * wt(0, k);
  }
};

// sci_w3_to_w2_average_kernel: a W3 field averaged to the faces of a W2 field,
// or (as the algorithms pass it) of a W2H field. The metadata names W2 for the
// output and the reciprocal multiplicity; w2_parts lets invoke accept W2H.
struct w3_to_w2_average_kernel {
  static constexpr const char* name = "w3_to_w2_average";
  static constexpr bool w2_parts = true;
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_INC, W2),   // field_w2
                                              field(GH_REAL, GH_READ, W3),  // field_w3
                                              field(GH_REAL, GH_READ, W2));  // rmultiplicity
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& field_w2, const psy::in<>& field_w3,
                               const psy::in<>& rmultiplicity) const {
    const int nlayers = col.nlayers;
    // Loop over horizontal faces
    for (int df = 0; df < 4; ++df)
      for (int k = 0; k < nlayers; ++k)
        field_w2(df, k) = field_w2(df, k) + field_w3(0, k) * rmultiplicity.dof(field_w2.index(df));
    // Vertical dofs, if the output field is in W2 rather than W2H
    if (field_w2.ndf() == 6) {
      constexpr int B = 4;
      field_w2(B, 0) = field_w3(0, 0);
      for (int k = 1; k <= nlayers - 1; ++k) field_w2(B, k) = 0.5 * (field_w3(0, k) + field_w3(0, k - 1));
      field_w2(B, nlayers) = field_w3(0, nlayers - 1);
    }
  }
};

// consistent_dispersion_kernel: the dispersion correction to a shifted-mesh
// horizontal flux from the prime mesh's dry flux (named W2 in the metadata, held
// on W2H) and the theta factor, on the faces the face selectors give this cell.
// The output is written with a discontinuous data pattern (NB in the Fortran).
struct consistent_dispersion_kernel {
  static constexpr const char* name = "consistent_dispersion";
  static constexpr bool w2_parts = true;
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(2)),  // flux_X_correction
                                              field(GH_REAL, GH_READ, W2),                            // dry_flux_prime
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(2)),   // theta_factor
                                              field(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),  // selector_ew
                                              field(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(3)));  // selector_ns
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& flux_X_correction,
                               const psy::in<>& dry_flux_prime, const psy::in<>& theta_factor,
                               const psy::in<int>& face_selector_ew, const psy::in<int>& face_selector_ns) const {
    const int nlayers_shifted = col.nlayers;
    const int ew = face_selector_ew(0, 0), ns = face_selector_ns(0, 0);
    for (int j = 1; j <= psy::abs(ew) + psy::abs(ns); ++j) {
      const int face = face_from_face_selector(j, ew, ns);
      // Faces in bottom layer: zero contribution
      flux_X_correction(face, 0) = 0.0;
      // No contributions to bottom or top layers, so loop over internal layers
      for (int k = 1; k <= nlayers_shifted - 2; ++k)
        flux_X_correction(face, k) = theta_factor(face, k) * (dry_flux_prime(face, k) - dry_flux_prime(face, k - 1));
      // Faces in top layer: zero contribution
      flux_X_correction(face, nlayers_shifted - 1) = 0.0;
    }
  }
};

// sci_inject_sh_w3_to_wt_kernel.
struct inject_sh_w3_to_wt_kernel {
  static constexpr const char* name = "inject_sh_w3_to_wt";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, Wtheta),                       // wt
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3)));   // sh
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& wt, const psy::in<>& sh) const {
    const int nlayers = col.nlayers;
    wt(0, 0) = (4.0 / 3.0) * sh(0, 0) - (1.0 / 3.0) * sh(0, 1);
    for (int k = 1; k <= nlayers - 1; ++k) wt(0, k) = sh(0, k);
    const int k = nlayers;
    wt(0, k) = -(1.0 / 3.0) * sh(0, k - 1) + (4.0 / 3.0) * sh(0, k);
  }
};

// theta_dispersion_factor_kernel.
struct theta_dispersion_factor_kernel {
  static constexpr const char* name = "theta_dispersion_factor";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, Wtheta),  // dtheta
                                              field(GH_REAL, GH_READ, Wtheta),   // theta
                                              field(GH_REAL, GH_READ, Wtheta),   // height_wt
                                              scalar(GH_LOGICAL, GH_READ));      // logspace
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& dtheta, const psy::in<>& theta,
                               const psy::in<>& height_wt, const bool logspace) const {
    const int nlayers = col.nlayers;
    dtheta(0, 0) = 0.25 * (theta(0, 1) - theta(0, 0));
    for (int k = 1; k <= nlayers - 1; ++k) {
      const r_def z_k = height_wt(0, k), z_kp1 = height_wt(0, k + 1), z_km1 = height_wt(0, k - 1);
      const r_def theta_kp1 = theta(0, k + 1), theta_k = theta(0, k), theta_km1 = theta(0, k - 1);
      const r_def dz = 0.5 * (z_kp1 - z_km1);
      r_def theta_factor;
      if (!logspace || psy::min(psy::min(theta_kp1, theta_k), theta_km1) < EPS_R_TRAN) {
        const r_def z_w2 = 0.25 * (2.0 * z_k + z_kp1 + z_km1);
        theta_factor = 0.25 * dz *
                       (theta_km1 * (2.0 * z_w2 - z_k - z_kp1) / ((z_km1 - z_k) * (z_km1 - z_kp1)) +
                        theta_k * (2.0 * z_w2 - z_km1 - z_kp1) / ((z_k - z_km1) * (z_k - z_kp1)) +
                        theta_kp1 * (2.0 * z_w2 - z_k - z_km1) / ((z_kp1 - z_k) * (z_kp1 - z_km1)));
      } else {
        const r_def lp = psy::log(theta_kp1), lk = psy::log(theta_k), lm = psy::log(theta_km1);
        const r_def a1 =
            ((lp - lk) * (lfric::idealised::fortran_real_pow(z_k, 2.0) - lfric::idealised::fortran_real_pow(z_km1, 2.0)) -
             (lk - lm) * (lfric::idealised::fortran_real_pow(z_kp1, 2.0) - lfric::idealised::fortran_real_pow(z_k, 2.0))) /
            ((z_kp1 - z_k) * (z_k - z_km1) * (z_km1 - z_kp1));
        const r_def a2 =
            -((lp - lk) * (z_k - z_km1) - (lk - lm) * (z_kp1 - z_k)) / ((z_kp1 - z_k) * (z_k - z_km1) * (z_km1 - z_kp1));
        theta_factor = 0.25 * dz * (a1 + 2.0 * a2 * z_k) * theta_k;
      }
      dtheta(0, k) = theta_factor;
    }
    const int k = nlayers;
    const r_def z_k = height_wt(0, k), z_km1 = height_wt(0, k - 1);
    const r_def theta_k = theta(0, k), theta_km1 = theta(0, k - 1);
    const r_def dz = z_k - z_km1;
    if (!logspace || psy::min(theta_k, theta_km1) < EPS_R_TRAN) {
      dtheta(0, k) = 0.25 * (theta_k - theta_km1);
    } else {
      const r_def a1 = (psy::log(theta_k) - psy::log(theta_km1)) / (z_k - z_km1);
      dtheta(0, k) = 0.25 * dz * a1 * theta_k;
    }
  }
};

// watkins_kernel: in each column, the vertical flux of the first V-H-V half
// step, adjusted from half the total so that no intermediate Lipschitz
// number exceeds a threshold where it can be avoided (watkins_column in
// ffsl.hpp). The port implements num_substeps = 1 only.
struct watkins_kernel {
  static constexpr const char* name = "watkins";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, W2V),                          // first_v_wind
                                              field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(2)),   // lipschitz_max
                                              field(GH_INTEGER, GH_WRITE, ANY_DISCONTINUOUS_SPACE(2)),  // failures
                                              field(GH_REAL, GH_READ, W2),                            // wind
                                              scalar(GH_REAL, GH_READ),                               // dt
                                              field(GH_REAL, GH_READ, W3),                            // detj
                                              scalar(GH_INTEGER, GH_READ));                           // num_substeps
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& first_v_wind,
                               const psy::out<>& lipschitz_max, const psy::out<int>& failures,
                               const psy::in<>& wind, const r_def dt, const psy::in<>& detj,
                               const int /*num_substeps: only 1 is ported*/) const {
    failures(0, 0) = 0;
    const auto wf = [&](const int face, const int k) { return wind(face, k); };
    const auto djk = [&](const int k) { return detj(0, k); };
    const auto fvk = [&](const int k) -> r_def& { return first_v_wind(0, k); };
    lipschitz_max(0, 0) = watkins_column(col.nlayers, wf, djk, dt, fvk, &failures(0, 0));
  }
};

// ---------------------------------------------------------------------------------------------------------------
// Vertical semi-Lagrangian transport: compute_vertical_linear_coef_kernel, compute_vertical_cubic_coef_kernel and
// vertical_cubic_sl_kernel, for W3 and Wtheta columns. The coefficients and the (one-based) levels they apply to
// are fields on the transported field's space, one value per level.
// ---------------------------------------------------------------------------------------------------------------

inline constexpr int vsl_max_levels = lfric::max_column_layers;  // the longest column (levels + 2)

KOKKOS_INLINE_FUNCTION r_def vsl_sign(const r_def a, const r_def b) { return Kokkos::copysign(Kokkos::fabs(a), b); }

// The departure points of a column, the part of compute_vertical_*_coef_code before the coefficients: one-based
// arrays (index 1..n) of the departure level k_dep, the departure height z_dep, the arrival heights z_arr and the
// level spacing dz, with n = nlayers + 1 on Wtheta and nlayers on W3 (the W3 points half way up).
struct SlDepartureColumn {
  int n;
#ifdef LFRIC_DYNAMIC_COLUMN_SCRATCH
  lfric::ColumnArray<int> k_dep;
  lfric::ColumnArray<r_def> z_dep, z_arr, dz;
  KOKKOS_INLINE_FUNCTION SlDepartureColumn(const lfric::ColumnStack& s, const int levels)
      : k_dep(s.take<int>(levels)), z_dep(s.take<r_def>(levels)), z_arr(s.take<r_def>(levels)), dz(s.take<r_def>(levels)) {}
#else
  int k_dep[vsl_max_levels];
  r_def z_dep[vsl_max_levels], z_arr[vsl_max_levels], dz[vsl_max_levels];
#endif
};
// The column scratch of a SlDepartureColumn and of sl_departure_column's own arrays
constexpr std::size_t sl_departure_column_bytes(const int levels) {
  return 3 * lfric::column_array_bytes<int>(levels) + 7 * lfric::column_array_bytes<r_def>(levels);
}

// (w2h_df >= 0: the W2H dof w2h_df, whose column averages this cell's with the neighbour across that face)
LFRIC_KERNEL void sl_departure_column(const psy::in_stencil2d<>& dep_dist_z, const psy::in_stencil2d<>& theta_height,
                                      const psy::Column& col, const bool wtheta, SlDepartureColumn& c,
                                      const int w2h_df = -1) {
  const int nlayers = col.nlayers;
  LFRIC_COLUMN_SCRATCH(col);
  LFRIC_COLUMN_ARRAY(int, int_disp, column_levels);
  LFRIC_COLUMN_ARRAY(int, k_dep, column_levels);
  LFRIC_COLUMN_ARRAY(r_def, frac_dist, column_levels);
  LFRIC_COLUMN_ARRAY(r_def, sign_offset, column_levels);
  LFRIC_COLUMN_ARRAY(r_def, z_arr, column_levels);
  LFRIC_COLUMN_ARRAY(r_def, z_dep, column_levels);
  const int dn = w2h_df >= 0 ? (dep_dist_z.size(w2h_df) < 2 ? dep_dist_z.size(w2h_df) : 2) - 1 : 0;
  const int tn = w2h_df >= 0 ? (theta_height.size(w2h_df) < 2 ? theta_height.size(w2h_df) : 2) - 1 : 0;
  for (int k = 1; k <= nlayers + 1; ++k) {
    r_def d;
    if (w2h_df >= 0) {
      d = 0.5 * (dep_dist_z(0, 0, 0, k - 1) + dep_dist_z(w2h_df, dn, 0, k - 1));
      z_arr[k] = 0.5 * (theta_height(0, 0, 0, k - 1) + theta_height(w2h_df, tn, 0, k - 1));
    } else {
      d = dep_dist_z(0, 0, 0, k - 1);
      z_arr[k] = theta_height(0, 0, 0, k - 1);
    }
    int_disp[k] = static_cast<int>(d);  // INT: towards zero
    frac_dist[k] = Kokkos::fabs(d - static_cast<r_def>(int_disp[k]));
    sign_offset[k] = 0.5 * (1.0 + vsl_sign(1.0, d));
  }
  k_dep[1] = 1;
  z_dep[1] = z_arr[1];
  for (int k = 2; k <= nlayers; ++k) {
    const int m = k - int_disp[k] - static_cast<int>(sign_offset[k]);
    k_dep[k] = m > 1 ? m : 1;
    z_dep[k] = z_arr[k_dep[k]] * (frac_dist[k] * sign_offset[k] + (1.0 - frac_dist[k]) * (1.0 - sign_offset[k])) +
               z_arr[k_dep[k] + 1] * ((1.0 - frac_dist[k]) * sign_offset[k] + frac_dist[k] * (1.0 - sign_offset[k]));
  }
  k_dep[nlayers + 1] = nlayers;
  z_dep[nlayers + 1] = z_arr[nlayers + 1];
  if (wtheta) {
    c.n = nlayers + 1;
    for (int k = 1; k <= nlayers + 1; ++k) {
      c.k_dep[k] = k_dep[k];
      c.z_dep[k] = z_dep[k];
      c.z_arr[k] = z_arr[k];
    }
    for (int k = 1; k <= nlayers; ++k) c.dz[k] = z_arr[k + 1] - z_arr[k];
    c.dz[nlayers + 1] = c.dz[nlayers];
    return;
  }
  c.n = nlayers;
  for (int k = 1; k <= nlayers; ++k) {
    c.z_dep[k] = 0.5 * (z_dep[k] + z_dep[k + 1]);
    c.z_arr[k] = 0.5 * (z_arr[k] + z_arr[k + 1]);
  }
  for (int k = 1; k <= nlayers - 1; ++k) c.dz[k] = c.z_arr[k + 1] - c.z_arr[k];
  c.dz[nlayers] = c.dz[nlayers - 1];
  for (int k = 1; k <= nlayers; ++k) {
    // min(z_arr_w3(nlayers), max(z_arr_w3(1), z_dep_w3)), as gfortran's MIN and MAX
    r_def v = c.z_dep[k];
    if (c.z_arr[1] > v) v = c.z_arr[1];
    if (v > c.z_arr[nlayers]) v = c.z_arr[nlayers];
    c.z_dep[k] = v;
  }
  c.k_dep[1] = 1;
  for (int k = 2; k <= nlayers - 1; ++k) {
    const int kmax = k_dep[k] > k_dep[k + 1] ? k_dep[k] : k_dep[k + 1];
    const int j_max = kmax < nlayers ? kmax : nlayers;
    const int j_min = k_dep[k] < k_dep[k + 1] ? k_dep[k] : k_dep[k + 1];
    int j_dep = j_min;
    for (int j = j_max; j >= j_min; --j)
      if (c.z_dep[k] > c.z_arr[j]) {
        j_dep = j;
        break;
      }
    c.k_dep[k] = j_dep;
  }
  c.k_dep[nlayers] = nlayers - 1;
}

// compute_vertical_linear_coef_kernel: the weights of the two levels around each departure point.
struct compute_vertical_linear_coef_kernel {
  static constexpr const char* name = "compute_vertical_linear_coef";
  static constexpr auto meta_args =
      psy::args(field(GH_REAL, GH_READ, psy::W2V, psy::STENCIL(psy::CROSS2D)),       // dep_dist_z
                field(GH_REAL, GH_READ, Wtheta, psy::STENCIL(psy::CROSS2D)),         // theta_height
                field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),                // linear_coef_1
                field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)));               // linear_coef_2
  static constexpr auto operates_on = CELL_COLUMN;
  static constexpr std::size_t column_scratch_bytes(const int levels) {
    return sl_departure_column_bytes(levels);
  }
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::in_stencil2d<>& dep_dist_z,
                               const psy::in_stencil2d<>& theta_height, const psy::out<>& coef_1,
                               const psy::out<>& coef_2) const {
    const int ndofs = coef_1.ndf() == 4 ? 4 : 1;  // (W2H: each face)
    for (int df = 0; df < ndofs; ++df) {
      LFRIC_COLUMN_SCRATCH(col);
      LFRIC_COLUMN_OBJECT(SlDepartureColumn, c);
      sl_departure_column(dep_dist_z, theta_height, col, coef_1.ndf() == 2, c, ndofs == 4 ? df : -1);
      for (int k = 1; k <= c.n; ++k) {
        const int km = c.k_dep[k];
        const r_def xi = (c.z_dep[k] - c.z_arr[km]) / c.dz[km];
        coef_2(df, k - 1) = xi;
        coef_1(df, k - 1) = 1.0 - xi;
      }
    }
  }
};

// compute_vertical_cubic_coef_kernel with hermite (compute_cubic_hermite_coeffs): the weights of four levels around
// each departure point and those levels (one-based).
struct compute_vertical_cubic_coef_kernel {
  static constexpr const char* name = "compute_vertical_cubic_coef";
  static constexpr auto meta_args =
      psy::args(field(GH_REAL, GH_READ, psy::W2V, psy::STENCIL(psy::CROSS2D)),       // dep_dist_z
                field(GH_REAL, GH_READ, Wtheta, psy::STENCIL(psy::CROSS2D)),         // theta_height
                field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),                // cubic_coef_1..4
                field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),
                field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),
                field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),
                field(GH_INTEGER, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),             // cubic_indices_1..4
                field(GH_INTEGER, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),
                field(GH_INTEGER, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),
                field(GH_INTEGER, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),
                psy::scalar(GH_LOGICAL, GH_READ));                                   // hermite
  static constexpr auto operates_on = CELL_COLUMN;
  static constexpr std::size_t column_scratch_bytes(const int levels) {
    return sl_departure_column_bytes(levels);
  }
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::in_stencil2d<>& dep_dist_z,
                               const psy::in_stencil2d<>& theta_height, const psy::out<>& coef_1,
                               const psy::out<>& coef_2, const psy::out<>& coef_3, const psy::out<>& coef_4,
                               const psy::out<int>& index_1, const psy::out<int>& index_2,
                               const psy::out<int>& index_3, const psy::out<int>& index_4,
                               const bool& hermite) const {
    const int ndofs = coef_1.ndf() == 4 ? 4 : 1;  // (W2H: each face)
    for (int df = 0; df < ndofs; ++df) {
    LFRIC_COLUMN_SCRATCH(col);
    LFRIC_COLUMN_OBJECT(SlDepartureColumn, c);
    sl_departure_column(dep_dist_z, theta_height, col, coef_1.ndf() == 2, c, ndofs == 4 ? df : -1);
    const int npts = c.n;
    for (int k = 1; k <= npts; ++k) {
      const int km = c.k_dep[k];
      r_def xi = (c.z_dep[k] - c.z_arr[km]) / c.dz[km];
      const int i1 = km - 1 > 1 ? km - 1 : 1, i2 = km, i3 = km + 1 < npts ? km + 1 : npts,
                i4 = km + 2 < npts ? km + 2 : npts;
      if (!hermite) {
        // compute_cubic_coeffs: Lagrange through the four levels, linear at the ends
        const r_def z1 = 0.0, z2 = z1 + c.dz[i1], z3 = z2 + c.dz[i2], z4 = z3 + c.dz[i3];
        xi = z2 + xi * (z3 - z2);
        const r_def d1 = (z1 - z2) * (z1 - z3) * (z1 - z4), d2 = (z2 - z1) * (z2 - z3) * (z2 - z4),
                    d3 = (z3 - z1) * (z3 - z2) * (z3 - z4), d4 = (z4 - z1) * (z4 - z2) * (z4 - z3);
        const r_def n1 = (xi - z2) * (xi - z3) * (xi - z4), n2 = (xi - z1) * (xi - z3) * (xi - z4),
                    n3 = (xi - z1) * (xi - z2) * (xi - z4), n4 = (xi - z1) * (xi - z2) * (xi - z3);
        r_def a = n1 / d1, b = n2 / d2, cc = n3 / d3, d = n4 / d4;
        if (i1 == i2 || i3 == i4) {
          a = 0.0;
          b = (z3 - xi) / (z3 - z2);
          cc = 1.0 - b;
          d = 0.0;
        }
        coef_1(df, k - 1) = a;
        coef_2(df, k - 1) = b;
        coef_3(df, k - 1) = cc;
        coef_4(df, k - 1) = d;
        index_1(df, k - 1) = i1;
        index_2(df, k - 1) = i2;
        index_3(df, k - 1) = i3;
        index_4(df, k - 1) = i4;
        continue;
      }
      const r_def alpha = c.dz[i1] / c.dz[i2];
      const r_def beta = c.dz[i3] / c.dz[i2];
      const r_def inv_1p_alpha = 1.0 / (1.0 + alpha);
      const r_def inv_1p_beta = 1.0 / (1.0 + beta);
      const r_def xip2 = xi * xi;
      const r_def xip3 = xi * (xi * xi);
      const r_def c1 = 2.0 * xip3 - 3.0 * xip2 + 1.0;
      const r_def c2 = 1.0 - c1;
      const r_def c3 = xip3 - 2.0 * xip2 + xi;
      const r_def c4 = xip3 - xip2;
      r_def a, b, cc, d;
      if (i1 == i2) {
        a = 0.0;
        b = c1 - c3 - c4 * inv_1p_beta;
        cc = c2 + c3;
        d = c4 * inv_1p_beta;
      } else if (i3 == i4) {
        a = -c3 * inv_1p_alpha;
        b = c1 - c4;
        cc = c2 + c4 + c3 * inv_1p_alpha;
        d = 0.0;
      } else {
        a = -c3 * inv_1p_alpha;
        b = c1 - c4 * inv_1p_beta;
        cc = c2 + c3 * inv_1p_alpha;
        d = c4 * inv_1p_beta;
      }
      coef_1(df, k - 1) = a;
      coef_2(df, k - 1) = b;
      coef_3(df, k - 1) = cc;
      coef_4(df, k - 1) = d;
      index_1(df, k - 1) = i1;
      index_2(df, k - 1) = i2;
      index_3(df, k - 1) = i3;
      index_4(df, k - 1) = i4;
    }
    }
  }
};

// vertical_cubic_sl_kernel: the field interpolated to the departure points with the cubic coefficients (in log space
// if asked), then made monotone (monotone 4 or 5, at order 1, 2 or 3) with the linear ones.
struct vertical_cubic_sl_kernel {
  static constexpr const char* name = "vertical_cubic_sl";
  static constexpr auto meta_args =
      psy::args(field(GH_REAL, psy::GH_READWRITE, ANY_DISCONTINUOUS_SPACE(1)),       // field
                field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(2)),                 // cubic_coef_1..4
                field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(2)),
                field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(2)),
                field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(2)),
                field(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(2)),              // cubic_indices_1..4
                field(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(2)),
                field(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(2)),
                field(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(2)),
                field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(2)),                 // linear_coef_1, 2
                field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(2)),
                psy::scalar(GH_INTEGER, GH_READ),                                    // monotone scheme
                psy::scalar(GH_INTEGER, GH_READ),                                    // monotone order
                psy::scalar(GH_LOGICAL, GH_READ));                                   // log_space
  static constexpr auto operates_on = CELL_COLUMN;
  static constexpr std::size_t column_scratch_bytes(const int levels) {
    return lfric::column_array_bytes<r_def>(4 * levels) + lfric::column_array_bytes<r_def>(levels);
  }
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& f, const psy::in<>& cc1,
                               const psy::in<>& cc2, const psy::in<>& cc3, const psy::in<>& cc4,
                               const psy::in<int>& ci1, const psy::in<int>& ci2, const psy::in<int>& ci3,
                               const psy::in<int>& ci4, const psy::in<>& lc1, const psy::in<>& lc2,
                               const int& monotone, const int& monotone_order, const bool& log_space) const {
    constexpr r_def eps_r_tran = 2.220446049250313e-16;
    const int nl = f.ndf() == 2 ? col.nlayers : col.nlayers - 1;
    const int ndofs = f.ndf() == 4 ? 2 : 1;  // (W2H: the W and S faces, as the Fortran)
    for (int df = 0; df < ndofs; ++df) {
    LFRIC_COLUMN_SCRATCH(col);
    LFRIC_COLUMN_ARRAY2(r_def, loc, 4, column_levels);
    LFRIC_COLUMN_ARRAY(r_def, dep, column_levels);
    for (int k = 1; k <= nl; ++k) {
      loc[0][k] = f(df, ci1(df, k - 1) - 1);
      loc[1][k] = f(df, ci2(df, k - 1) - 1);
      loc[2][k] = f(df, ci3(df, k - 1) - 1);
      loc[3][k] = f(df, ci4(df, k - 1) - 1);
    }
    for (int k = 1; k <= nl; ++k) {
      const r_def a = cc1(df, k - 1), b = cc2(df, k - 1), c = cc3(df, k - 1), d = cc4(df, k - 1);
      if (log_space) {
        r_def l[4];
        for (int i = 0; i < 4; ++i) {
          const r_def v = Kokkos::fabs(loc[i][k]);
          l[i] = lfric::dlibm::log(v > eps_r_tran ? v : eps_r_tran);
        }
        dep[k] = lfric::dlibm::exp(a * l[0] + b * l[1] + c * l[2] + d * l[3]);
      } else {
        dep[k] = a * loc[0][k] + b * loc[1][k] + c * loc[2][k] + d * loc[3][k];
      }
    }
    if (monotone != 1) {
      // monotone_cubic_sl
      for (int k = 1; k <= nl; ++k) {
        const r_def f1 = loc[0][k], f2 = loc[1][k], f3 = loc[2][k], f4 = loc[3][k], fd = dep[k];
        r_def tau;
        if (monotone == 4) {
          tau = 0.5 + vsl_sign(0.5, (f2 - fd) * (f3 - fd));
        } else {
          tau = (0.5 + vsl_sign(0.5, (f2 - fd) * (f3 - fd))) *
                (1.0 - (0.5 + vsl_sign(0.5, (f2 - f1) * (f3 - f4))) * (0.5 + vsl_sign(0.5, (fd - f2) * (f2 - f1))));
        }
        const r_def l1 = lc1(df, k - 1), l2 = lc2(df, k - 1);
        if (monotone_order == 1) {
          // MIN(MAX(f2, f3), MAX(fd, MIN(f2, f3)))
          const r_def mx23 = f3 > f2 ? f3 : f2, mn23 = f3 < f2 ? f3 : f2;
          const r_def inner = mn23 > fd ? mn23 : fd;
          const r_def m = inner < mx23 ? inner : mx23;
          dep[k] = (1.0 - tau) * fd + tau * m;
        } else if (monotone_order == 2) {
          dep[k] = (1.0 - tau) * fd + tau * (l1 * f2 + l2 * f3);
        } else {
          const r_def sigma = 0.5 + vsl_sign(0.5, (fd - f2) * (f3 - f2));
          dep[k] = (1.0 - tau) * fd + tau * ((1.0 - sigma) * (f2 + (f3 - f2) * (l2 * (l2 * l2))) +
                                             sigma * (f3 - (f3 - f2) * (l1 * (l1 * l1))));
        }
      }
    }
    for (int k = 1; k <= nl; ++k) f(df, k - 1) = dep[k];
    }
  }
};

}  // namespace gungho_model::ffsl_k
