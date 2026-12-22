// Kernels of the nudging towards a reference file (see nudging.cpp): ports of newtonian_nudging_kernel_mod and
// convolution_2d_kernel_mod. Their PSy layer is hand-written (psykal_lite_mod: invoke_newtonian_nudging_kernel_type and
// invoke_convolution_2d_kernel_type): a loop over the owned cells, the stencil field exchanged to the stencil's depth
// if dirty, and the increment set dirty. That is what psy::invoke derives from the metadata.
#pragma once

#include <algorithm>

#include "infrastructure/constants.hpp"
#include "infrastructure/kernel.hpp"
#include "components/science/coordinates.hpp"
#include "science/gungho/dynamics_kernels.hpp"

namespace gungho_model::nudging_kernels {

using lfric::r_def;
namespace psy = lfric::psy;
using psy::ANY_DISCONTINUOUS_SPACE;
using psy::CELL_COLUMN;
using psy::GH_BASIS;
using psy::GH_EVALUATOR;
using psy::GH_INTEGER;
using psy::GH_READ;
using psy::GH_REAL;
using psy::GH_WRITE;
using psy::REGION;
using psy::W3;
using psy::Wtheta;
using psy::STENCIL;
using psy::ANY_SPACE;
using psy::field;
using psy::field_vector;
using psy::scalar;
using psy::scalar_array;

// The levels of a column the nudging touches (the two kernels share these lines): from min_level to max_level, no higher
// than the tropopause (less 1 for W3, whose levels lie between the Wtheta ones) and the top of the column.
KOKKOS_INLINE_FUNCTION int min_level_loc(const int min_level) { return std::max(min_level, 0); }
KOKKOS_INLINE_FUNCTION int max_level_loc(const int nlayers, const int ndf_3d, const int max_level, const int tropopause) {
  const int nl = nlayers - 2 + ndf_3d;  // nlayers for Wtheta, nlayers - 1 for W3
  return std::max(std::min(std::min(max_level, tropopause - 2 + ndf_3d), nl), 0);
}

// newtonian_nudging_kernel: the increment towards the reference field, level by level, weighted in time and the vertical.
struct newtonian_nudging_kernel {
  static constexpr const char* name = "newtonian_nudging";
  static constexpr auto meta_args = psy::args(
      field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),     // increment
      field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(1)),      // field_in
      field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(1)),      // field_ref
      scalar_array(GH_REAL, GH_READ),                           // vert_weights
      field(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(2)),   // tropopause_level
      scalar(GH_INTEGER, GH_READ),                              // min_level
      scalar(GH_INTEGER, GH_READ),                              // max_level
      scalar(GH_REAL, GH_READ));                                // time_weight
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& increment, const psy::in<>& field_in,
                               const psy::in<>& field_ref, const psy::ScalarArray<r_def>& vert_weights,
                               const psy::in<int>& tropopause_level, const int min_level, const int max_level,
                               const r_def time_weight) const {
    const int lo = min_level_loc(min_level);
    const int hi = max_level_loc(col.nlayers, increment.ndf(), max_level, tropopause_level(0, 0));
    // vert_weights start from 1 in the Fortran (whether W3 or Wtheta): index k here
    for (int k = lo; k <= hi; ++k) increment(0, k) = (field_ref(0, k) - field_in(0, k)) * time_weight * vert_weights(k);
  }
};

// convolution_2d_kernel: the weighted sum of the difference field over the cell's REGION stencil (weights: a multidata
// field of the stencil's size, one value per stencil cell), then the time and vertical weights. It updates what the
// algorithm has set to zero.
struct convolution_2d_kernel {
  static constexpr const char* name = "convolution_2d";
  static constexpr auto meta_args = psy::args(
      field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),                   // filtered_field
      field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(1), STENCIL(REGION)),   // field_in
      scalar_array(GH_REAL, GH_READ),                                         // vert_weights
      field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(9)),                    // conv_weights (multidata)
      field(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(2)),                 // tropopause_level
      scalar(GH_INTEGER, GH_READ),                                            // min_level
      scalar(GH_INTEGER, GH_READ),                                            // max_level
      scalar(GH_REAL, GH_READ));                                              // time_weight
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& filtered_field,
                               const psy::in_stencil<>& field_in, const psy::ScalarArray<r_def>& vert_weights,
                               const psy::in<>& conv_weights, const psy::in<int>& tropopause_level, const int min_level,
                               const int max_level, const r_def time_weight) const {
    const int lo = min_level_loc(min_level);
    const int hi = max_level_loc(col.nlayers, filtered_field.ndf(), max_level, tropopause_level(0, 0));
    for (int i = 0; i < field_in.size(); ++i)
      for (int k = lo; k <= hi; ++k) filtered_field(0, k) = filtered_field(0, k) + field_in(i, 0, k) * conv_weights(0, i);
    for (int k = lo; k <= hi; ++k) filtered_field(0, k) = filtered_field(0, k) * time_weight * vert_weights(k);
  }
};

// convolution_2d_weights_kernel: the weights of the 2D convolution, one multidata value per cell of the REGION stencil: a
// sum of Legendre polynomials (wavenumbers kmin to kmax) of the cosine of the central angle between the cell centres,
// times a Gaussian envelope of the angle, normalised to a sum of one. The cell centre is the chi of the prime mesh in
// the bottom layer evaluated at the node of the weights' space (the coordinates and panel_id are read through REGION
// stencils, so a neighbour's centre is the same sum over its own dofs). `transform` stands in for geometry, topology,
// coord_system and scaled_radius.
struct convolution_2d_weights_kernel {
  static constexpr const char* name = "convolution_2d_weights";
  static constexpr auto meta_args = psy::args(
      field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(9)),                                    // weights (multidata)
      field_vector<3>(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(7), STENCIL(REGION)),          // chi
      field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3), STENCIL(REGION)),                    // panel_id
      scalar(GH_INTEGER, GH_READ),                                                             // kmax
      scalar(GH_INTEGER, GH_READ),                                                             // kmin
      scalar(GH_REAL, GH_READ));                                                               // sigma
  static constexpr auto meta_funcs = psy::funcs(psy::func(ANY_DISCONTINUOUS_SPACE(7), GH_BASIS));
  static constexpr auto gh_shape = GH_EVALUATOR;
  static constexpr auto operates_on = CELL_COLUMN;
  lfric::coords::ChiTransform transform;

  LFRIC_KERNEL void operator()(const psy::Column&, const psy::out<>& weights, const psy::in_stencil_vector<3>& chi,
                               const psy::in_stencil<>& panel_id, const int kmax, const int kmin, const r_def sigma,
                               const psy::Basis& basis_chi) const {
    // the longitude and latitude of the centre of stencil cell i (0 is the cell itself)
    const auto centre = [&](const int i, r_def& lon, r_def& lat) {
      r_def chi1 = 0.0, chi2 = 0.0, chi3 = 0.0;
      for (int df = 0; df < chi.ndf(); ++df) {
        chi1 = chi1 + basis_chi(0, df, 0) * chi(0, i, df, 0);
        chi2 = chi2 + basis_chi(0, df, 0) * chi(1, i, df, 0);
        chi3 = chi3 + basis_chi(0, df, 0) * chi(2, i, df, 0);
      }
      const int panel = static_cast<int>(panel_id(i, 0, 0));
      r_def radius;
      lfric::kernels::chi2llr(transform, chi1, chi2, chi3, panel, lon, lat, radius);
    };
    r_def lon_c, lat_c;
    centre(0, lon_c, lat_c);
    const int stencil_size = chi.size();
    for (int i = 0; i < stencil_size; ++i) {
      r_def lon_i, lat_i;
      centre(i, lon_i, lat_i);
      r_def dist;
      if (psy::abs(lon_c - lon_i) < 10.0 * lfric::coords::EPS &&
          psy::abs(lat_c - lat_i) < 10.0 * lfric::coords::EPS) {
        dist = 0.0;
      } else {
        // central_angle
        const r_def deltalong = lon_i - lon_c;
        dist = psy::acos(psy::sin(lat_c) * psy::sin(lat_i) + psy::cos(lat_c) * psy::cos(lat_i) * psy::cos(deltalong));
      }
      const r_def cos_dist = psy::cos(dist);
      weights(0, i) = 0.0;
      const r_def P_0 = 1.0, P_1 = cos_dist;
      if (kmin == 0) weights(0, i) = weights(0, i) + 1.0 / (4.0 * lfric::PI) * P_0;
      if (kmin <= 1 && kmax >= 1) weights(0, i) = weights(0, i) + 3.0 / (4.0 * lfric::PI) * P_1;
      r_def P_lm2 = P_0, P_lm1 = P_1;
      if (kmax >= 2) {
        for (int l = 2; l <= kmax; ++l) {
          const r_def l_real = static_cast<r_def>(l);
          const r_def P_l = ((2.0 * l_real - 1.0) * cos_dist * P_lm1 - (l_real - 1.0) * P_lm2) / l_real;
          weights(0, i) = weights(0, i) + ((2.0 * l_real + 1.0) / (4.0 * lfric::PI) * P_l);
          P_lm2 = P_lm1;
          P_lm1 = P_l;
        }
      }
      const r_def x = dist / sigma;
      weights(0, i) = weights(0, i) * psy::exp(-0.5 * (x * x));
    }
    r_def sum_weights = 0.0;
    for (int i = 0; i < stencil_size; ++i) sum_weights = sum_weights + weights(0, i);
    if (psy::abs(sum_weights) > 0.0)
      for (int i = 0; i < stencil_size; ++i) weights(0, i) = weights(0, i) / sum_weights;
  }
};

// nudging_ecmwf_vert_interp_kernel: the reference temperature (as theta), u and v on the ECMWF hybrid levels of the file
// interpolated to the model's levels, linearly in log pressure. The pressures of the file's levels come from the hybrid
// coefficients (A and B of the half levels, the first and last `nudge_levels` + 1 of them: ak, bk) and the surface pressure.
// (Pressure arrays are on the stack: the levels of the file are at most 137, the model's at most max_column_layers, which
// nudging_initialise checks.) ak and bk are arrays the device can read, not the host tables of ecmwf_levels.hpp.
struct nudging_ecmwf_vert_interp_kernel {
  static constexpr const char* name = "nudging_ecmwf_vert_interp";
  static constexpr int max_nudge_levels = 137;
  static constexpr auto meta_args = psy::args(
      field(GH_REAL, GH_WRITE, Wtheta),                        // theta_mod
      field(GH_REAL, GH_WRITE, W3),                            // u_mod
      field(GH_REAL, GH_WRITE, W3),                            // v_mod
      field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(1)),     // t_nudge (multidata)
      field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(1)),     // u_nudge
      field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(1)),     // v_nudge
      field(GH_REAL, GH_READ, Wtheta),                         // exner_wth
      field(GH_REAL, GH_READ, W3),                             // exner_w3
      field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(2)),     // ln_surfp
      scalar(GH_REAL, GH_READ),                                // p_zero
      scalar(GH_REAL, GH_READ),                                // kappa
      scalar(GH_INTEGER, GH_READ));                            // nudge_levels
  static constexpr auto operates_on = CELL_COLUMN;
  psy::ScalarArray<r_def> ak_ec;  // the file's A and B at the half levels 0 to nudge_levels (ecmwf_level_support_mod)
  psy::ScalarArray<r_def> bk_ec;
  static constexpr std::size_t column_scratch_bytes(const int levels) {
    return 4 * lfric::column_array_bytes<r_def>(max_nudge_levels) + 2 * lfric::column_array_bytes<r_def>(levels);
  }
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& theta_mod, const psy::out<>& u_mod,
                               const psy::out<>& v_mod, const psy::in<>& t_nudge, const psy::in<>& u_nudge,
                               const psy::in<>& v_nudge, const psy::in<>& exner_wth, const psy::in<>& exner_w3,
                               const psy::in<>& ln_surfp, const r_def p_zero, const r_def kappa,
                               const int nudge_levels) const {
    const int nlayers = col.nlayers;
    // 1-based, as the Fortran: x[i - 1]
    LFRIC_COLUMN_SCRATCH(col);
    LFRIC_COLUMN_ARRAY(r_def, p_nudge, max_nudge_levels);
    LFRIC_COLUMN_ARRAY(r_def, theta_int, max_nudge_levels);
    LFRIC_COLUMN_ARRAY(r_def, u_int, max_nudge_levels);
    LFRIC_COLUMN_ARRAY(r_def, v_int, max_nudge_levels);
    LFRIC_COLUMN_ARRAY(r_def, press_wth, column_levels);  // (1:nlayers)
    LFRIC_COLUMN_ARRAY(r_def, press_w3, column_levels);   // (0:nlayers-1)
    for (int k = 1; k <= nudge_levels; ++k) {
      const int j = nudge_levels + 1 - k;
      const r_def ak_int = 0.5 * (ak_ec(j - 1) + ak_ec(j));
      const r_def bk_int = 0.5 * (bk_ec(j - 1) + bk_ec(j));
      p_nudge[k - 1] = ak_int + bk_int * psy::exp(ln_surfp(0, 0));
    }
    const r_def inv_kappa = 1.0 / kappa;
    for (int k = 0; k <= nlayers - 1; ++k) {
      const int kth = k + 1;
      press_wth[kth - 1] = p_zero * psy::pow(exner_wth(0, kth), inv_kappa);
      press_w3[k] = p_zero * psy::pow(exner_w3(0, k), inv_kappa);
    }
    for (int k = 0; k <= nudge_levels - 1; ++k) {
      theta_int[k] = t_nudge(0, k) * psy::pow(p_zero / p_nudge[k], kappa);
      u_int[k] = u_nudge(0, k);
      v_int[k] = v_nudge(0, k);
    }
    const auto pw = [&](const int k) { return press_w3[k]; };           // press_in_w3(k)
    const auto pt = [&](const int kth) { return press_wth[kth - 1]; };  // press_in_wth(kth)
    int l = 1, m = l + 1, lth = 1, mth = lth + 1;
    while (pw(1) < p_nudge[m - 1] && m < nudge_levels) {  // press_in_w3(1) of the first search is the Fortran's, not level 0
      l = l + 1;
      m = l + 1;
    }
    while (pt(1) < p_nudge[mth - 1] && mth < nudge_levels) {
      lth = lth + 1;
      mth = lth + 1;
    }
    for (int k = 0; k <= nlayers - 1; ++k) {
      const int kth = k + 1;
      r_def step_w3 = psy::log(pw(k)) - psy::log(p_nudge[l - 1]);
      step_w3 = step_w3 / (psy::log(p_nudge[l]) - psy::log(p_nudge[l - 1]));
      r_def step_wth = psy::log(pt(kth)) - psy::log(p_nudge[lth - 1]);
      step_wth = step_wth / (psy::log(p_nudge[lth]) - psy::log(p_nudge[lth - 1]));
      step_w3 = fmax2(fmin2(step_w3, 2.0), -1.0);
      step_wth = fmax2(fmin2(step_wth, 2.0), -1.0);
      r_def delta = u_int[m - 1] - u_int[l - 1];
      u_mod(0, k) = u_int[l - 1] + delta * step_w3;
      delta = v_int[m - 1] - v_int[l - 1];
      v_mod(0, k) = v_int[l - 1] + delta * step_w3;
      delta = theta_int[mth - 1] - theta_int[lth - 1];
      theta_mod(0, kth) = theta_int[lth - 1] + delta * step_wth;
      if (kth < nlayers) {
        mth = lth + 1;
        while (pt(kth + 1) < p_nudge[mth - 1] && mth < nudge_levels) {
          lth = lth + 1;
          mth = lth + 1;
        }
      }
      if (k < nlayers - 1) {
        m = l + 1;
        while (pw(k + 1) < p_nudge[m - 1] && m < nudge_levels) {
          l = l + 1;
          m = l + 1;
        }
      }
    }
    theta_mod(0, 0) = theta_mod(0, 1);
  }

 private:
  // Fortran's MAX / MIN of two reals as gfortran compiles them (physics::fmax2 / fmin2)
  KOKKOS_INLINE_FUNCTION static r_def fmax2(const r_def a, const r_def b) { return (b > a || a != a) ? b : a; }
  KOKKOS_INLINE_FUNCTION static r_def fmin2(const r_def a, const r_def b) { return (b < a || a != a) ? b : a; }
};

// prolong_scalar_linear_kernel (sci_prolong_scalar_linear_kernel_mod, recovery_order_linear): each fine cell under a coarse
// cell takes a linear reconstruction about the coarse cell's value from the four neighbours of its CROSS stencil; a cell
// without all four neighbours (a corner of the cubed sphere) gives the coarse value. The Fortran tests `2*y_idx ==
// ncell_fine_per_coarse_y` for the central row (not `... + 1` as for x): reproduced as written (harmless: in the central row of
// an odd ratio y_fine is exactly 0, and for an even ratio the test is never true).
struct prolong_scalar_linear_kernel {
  static constexpr const char* name = "prolong_scalar_linear";
  static constexpr auto meta_args = psy::args(
      field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1), psy::GH_FINE),
      field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(2), STENCIL(psy::CROSS), psy::GH_COARSE));
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::CellMap& cell_map, const psy::inout_fine<>& fine,
                               const psy::in_stencil<>& coarse) const {
    const int nx_i = cell_map.ncpc_x(), ny_i = cell_map.ncpc_y();
    const r_def nx = static_cast<r_def>(nx_i), ny = static_cast<r_def>(ny_i);
    const int top_df = col.nlayers - 2 + coarse.ndf();
    const bool full = coarse.size() == 5;
    for (int y_idx = 1; y_idx <= ny_i; ++y_idx)
      for (int x_idx = 1; x_idx <= nx_i; ++x_idx) {
        const int cell = cell_map(x_idx - 1, y_idx - 1);
        for (int k = 0; k <= top_df; ++k) {
          const r_def coeff_c = coarse(0, 0, k);
          if (!full) {
            fine(cell, 0, k) = coeff_c;
            continue;
          }
          const r_def x_fine = static_cast<r_def>(x_idx) - 0.5 - 0.5 * nx;
          const r_def y_fine = static_cast<r_def>(y_idx) - 0.5 - 0.5 * ny;
          r_def coeff_a, coeff_b;
          if (2 * x_idx < nx_i + 1) {
            coeff_a = -(coarse(1, 0, k) - coeff_c) / nx;
          } else if (2 * x_idx == nx_i + 1) {
            coeff_a = 0.0;
          } else {
            coeff_a = (coarse(3, 0, k) - coeff_c) / nx;
          }
          if (2 * y_idx < ny_i + 1) {
            coeff_b = -(coarse(4, 0, k) - coeff_c) / ny;
          } else if (2 * y_idx == ny_i) {
            coeff_b = 0.0;
          } else {
            coeff_b = (coarse(2, 0, k) - coeff_c) / ny;
          }
          fine(cell, 0, k) = coeff_a * x_fine + coeff_b * y_fine + coeff_c;
        }
      }
  }
};

}  // namespace gungho_model::nudging_kernels
