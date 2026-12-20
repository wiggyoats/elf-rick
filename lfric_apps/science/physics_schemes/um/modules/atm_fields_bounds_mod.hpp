// Mirror of atm_fields_bounds_mod (UM): the array_dims bounds derived type and the
// pdims/tdims module variables the boundary-layer/cloud routines read. Bounds are
// set from the sizes (um_sizes_init: row_length = ncells, rows = 1).
#pragma once

#include "ukca/host/atm_fields_bounds_mod.hpp"

namespace lfric::physics::atm_fields_bounds_mod {

// struct array_dims: in UKCA's host interface (ukca/host/atm_fields_bounds_mod.hpp), which UKCA reads tdims through.

extern array_dims pdims, tdims;  // (host_module_variables.cpp)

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


// (added for CoMorph) the other bounds the UM code reads. LFRic's um_sizes_init calls
// atm_fields_bounds_init with all halos 0, so the _s and _l bounds equal the plain ones
// (wdims/tdims run k = 0..model_levels, pdims/udims/vdims k = 1..model_levels).
inline array_dims wdims{}, wdims_s{}, wdims_l{}, tdims_s{}, tdims_l{}, pdims_s{}, pdims_l{}, udims{}, vdims{};

inline void set_bounds_all(int row_length, int rows, int model_levels) {
  set_bounds(row_length, rows, model_levels);
  wdims = tdims;
  wdims_s = wdims_l = tdims_s = tdims_l = tdims;
  pdims_s = pdims_l = pdims;
  udims = vdims = pdims;
}

// (added for the USSP spectral gravity-wave drag) with all halos 0, as the other _s bounds
inline array_dims udims_s{}, vdims_s{};
inline void set_bounds_uv_s() { udims_s = vdims_s = pdims; }

}  // namespace lfric::physics::atm_fields_bounds_mod
