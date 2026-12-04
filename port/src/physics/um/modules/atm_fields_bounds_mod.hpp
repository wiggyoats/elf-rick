// Mirror of atm_fields_bounds_mod (UM): the array_dims bounds derived type and the
// pdims/tdims module variables the boundary-layer/cloud routines read. Bounds are
// set from the sizes (um_sizes_init: row_length = ncells, rows = 1).
#pragma once

namespace lfric::physics::atm_fields_bounds_mod {

struct array_dims {
  int i_start, i_end, i_len;
  int j_start, j_end, j_len;
  int k_start, k_end, k_len;
  int halo_i, halo_j;
};

inline array_dims pdims{}, tdims{};

// atm_fields_bounds_mod set-up from the UM sizes (single column set: ncells in i).
inline void set_bounds(int row_length, int rows, int model_levels) {
  pdims.i_start = 1; pdims.i_end = row_length; pdims.i_len = row_length;
  pdims.j_start = 1; pdims.j_end = rows; pdims.j_len = rows;
  pdims.k_start = 1; pdims.k_end = model_levels; pdims.k_len = model_levels;
  pdims.halo_i = 0; pdims.halo_j = 0;
  // tdims = wdims: k runs 0..model_levels
  tdims.i_start = 1; tdims.i_end = row_length; tdims.i_len = row_length;
  tdims.j_start = 1; tdims.j_end = rows; tdims.j_len = rows;
  tdims.k_start = 0; tdims.k_end = model_levels; tdims.k_len = model_levels + 1;
  tdims.halo_i = 0; tdims.halo_j = 0;
}

}  // namespace lfric::physics::atm_fields_bounds_mod
