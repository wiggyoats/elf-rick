// Kernels of print_field_stats_alg (see ffsl.cpp): ports of sci_compute_latlon_kernel_mod and field_stats_kernel_mod,
// each a functor carrying the Fortran kernel's metadata, with an operator() for one column, run by psy::invoke.
// `transform` stands in for compute_latlon's geometry, topology, coord_system and scaled_radius arguments, as in
// components/science/kernels.hpp.
#pragma once

#include "infrastructure/constants.hpp"
#include "infrastructure/kernel.hpp"
#include "components/science/coordinates.hpp"
#include "science/gungho/dynamics_kernels.hpp"

namespace gungho_model::field_stats {

using lfric::r_def;
namespace psy = lfric::psy;
using psy::ANY_DISCONTINUOUS_SPACE;
using psy::ANY_SPACE;
using psy::CELL_COLUMN;
using psy::GH_BASIS;
using psy::GH_EVALUATOR;
using psy::GH_READ;
using psy::GH_REAL;
using psy::GH_WRITE;
using psy::field;
using psy::field_vector;
using psy::scalar;

// compute_latlon_kernel: the longitude and latitude at each node of the field's space, from the coordinate field
// (whose basis functions are evaluated at those nodes). The field is on the 2D mesh and the coordinates on the prime
// one, read in the bottom layer, as the Fortran passes get_coordinates(mesh), which for a 2D mesh is the prime
// mesh's.
struct compute_latlon_kernel {
  static constexpr const char* name = "compute_latlon";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, ANY_SPACE(1)),                // latitude
                                              field(GH_REAL, GH_WRITE, ANY_SPACE(1)),                // longitude
                                              field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(9)),       // chi
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3)));  // panel_id
  static constexpr auto meta_funcs = psy::funcs(psy::func(ANY_SPACE(9), GH_BASIS));
  static constexpr auto gh_shape = GH_EVALUATOR;
  static constexpr auto operates_on = CELL_COLUMN;
  lfric::coords::ChiTransform transform;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& latitude, const psy::out<>& longitude,
                               const psy::in_vector<3>& chi, const psy::in<>& panel_id,
                               const psy::Basis& basis_chi) const {
    const int ipanel = static_cast<int>(panel_id(0, 0));
    for (int k = 0; k < col.nlayers; ++k)
      for (int df_x = 0; df_x < latitude.ndf(); ++df_x) {
        r_def coords[3] = {0.0, 0.0, 0.0};
        for (int df_chi = 0; df_chi < chi.ndf(); ++df_chi) {
          coords[0] = coords[0] + chi(0, df_chi, k) * basis_chi(0, df_chi, df_x);
          coords[1] = coords[1] + chi(1, df_chi, k) * basis_chi(0, df_chi, df_x);
          coords[2] = coords[2] + chi(2, df_chi, k) * basis_chi(0, df_chi, df_x);
        }
        r_def lon, lat, radius;
        lfric::kernels::chi2llr(transform, coords[0], coords[1], coords[2], ipanel, lon, lat, radius);
        latitude(df_x, k) = lat;
        longitude(df_x, k) = lon;
      }
  }
};

// field_stats_kernel: for each column, the number of values at or beyond the print limits, and the level, latitude,
// longitude and height of the first value at the field's maximum and at its minimum (and a flag that there is one),
// written on the 2D mesh. Wtheta (two dofs a column, levels 0..nlayers), W3 and W2H (four dofs, as in the Fortran).
struct field_stats_kernel {
  static constexpr const char* name = "field_stats";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(1)),   // field
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(1)),   // height
                                              scalar(GH_REAL, GH_READ),                              // fmax
                                              scalar(GH_REAL, GH_READ),                              // fmin
                                              scalar(GH_REAL, GH_READ),                              // fmax_excess
                                              scalar(GH_REAL, GH_READ),                              // fmin_excess
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(2)),   // latitude
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(2)),   // longitude
                                              field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(2)),  // max_lev
                                              field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(2)),  // min_lev
                                              field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(2)),  // max_excess_count
                                              field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(2)),  // min_excess_count
                                              field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(2)),  // max_count
                                              field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(2)),  // min_count
                                              field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(2)),  // max_lat
                                              field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(2)),  // min_lat
                                              field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(2)),  // max_lon
                                              field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(2)),  // min_lon
                                              field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(2)),  // max_height
                                              field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(2))); // min_height
  static constexpr auto operates_on = CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::in<>& f, const psy::in<>& height, const r_def fmax,
                               const r_def fmin, const r_def fmax_excess, const r_def fmin_excess,
                               const psy::in<>& latitude, const psy::in<>& longitude, const psy::out<>& max_lev,
                               const psy::out<>& min_lev, const psy::out<>& max_excess_count,
                               const psy::out<>& min_excess_count, const psy::out<>& max_count,
                               const psy::out<>& min_count, const psy::out<>& max_lat, const psy::out<>& min_lat,
                               const psy::out<>& max_lon, const psy::out<>& min_lon, const psy::out<>& max_height,
                               const psy::out<>& min_height) const {
    const int ndf_3d = f.ndf();
    const int df_max = ndf_3d == 4 ? 4 : 1;
    const int k_max = ndf_3d == 2 ? col.nlayers : col.nlayers - 1;
    for (int df = 0; df < df_max; ++df) {
      max_excess_count(df, 0) = 0.0;
      min_excess_count(df, 0) = 0.0;
      for (int k = 0; k <= k_max; ++k) {
        if (f(df, k) >= fmax_excess) max_excess_count(df, 0) = max_excess_count(df, 0) + 1.0;
        if (f(df, k) <= fmin_excess) min_excess_count(df, 0) = min_excess_count(df, 0) + 1.0;
      }
    }
    for (int df = 0; df < df_max; ++df)
      for (int k = 0; k <= k_max; ++k)
        if (f(df, k) >= fmax) {
          max_lev(df, 0) = static_cast<r_def>(k);
          max_lat(df, 0) = latitude(df, 0);
          max_lon(df, 0) = longitude(df, 0);
          max_height(df, 0) = height(df, k);
          max_count(df, 0) = 1.0;
          break;
        }
    for (int df = 0; df < df_max; ++df)
      for (int k = 0; k <= k_max; ++k)
        if (f(df, k) <= fmin) {
          min_lev(df, 0) = static_cast<r_def>(k);
          min_lat(df, 0) = latitude(df, 0);
          min_lon(df, 0) = longitude(df, 0);
          min_height(df, 0) = height(df, k);
          min_count(df, 0) = 1.0;
          break;
        }
  }
};

}  // namespace gungho_model::field_stats
