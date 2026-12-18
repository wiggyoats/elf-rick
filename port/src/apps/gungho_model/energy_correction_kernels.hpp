// Kernels of the energy correction (compute_total_mass_alg, compute_total_energy_alg with integral_method 'fd', and
// update_energy_correction_alg): each a functor carrying the Fortran kernel's metadata, with an operator() for one
// column, run by psy::invoke. See energy_correction.cpp for the algorithms that call them.
#pragma once

#include <Kokkos_Core.hpp>

#include "infrastructure/constants.hpp"
#include "infrastructure/kernel.hpp"
#include "infrastructure/reference_element.hpp"

namespace gungho_model::encorr {

using lfric::r_def;
namespace psy = lfric::psy;
using psy::ANY_DISCONTINUOUS_SPACE;
using psy::CELL_COLUMN;
using psy::GH_LOGICAL;
using psy::GH_READ;
using psy::GH_READWRITE;
using psy::GH_REAL;
using psy::GH_WRITE;
using psy::W2;
using psy::W3;
using psy::Wtheta;
using psy::field;
using psy::scalar;

// sci_calc_da_msl_proj_kernel (calc_da_msl_proj_code): the area of a cell's top face, projected to mean sea level on
// the sphere. (The Fortran passes the geometry and the spherical enumeration; here spherical is their comparison.)
struct calc_da_msl_proj_kernel {
  static constexpr const char* name = "calc_da_msl_proj";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_READ, W2),                           // dA_at_w2
                                              field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),  // dA_msl_proj
                                              scalar(GH_REAL, GH_READ),                              // radius
                                              scalar(GH_REAL, GH_READ),                              // domain_height
                                              scalar(GH_LOGICAL, GH_READ));                          // spherical
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::in<>& da_at_w2, const psy::out<>& da_msl_proj,
                               const r_def radius, const r_def domain_height, const bool spherical) const {
    const r_def ratio = radius / (radius + domain_height);
    if (spherical)
      da_msl_proj(0, 0) = da_at_w2(lfric::ref::B, col.nlayers) * (ratio * ratio);
    else
      da_msl_proj(0, 0) = da_at_w2(lfric::ref::B, col.nlayers);
  }
};

// compute_column_integral_kernel (compute_column_integral_code): the integral of a W3 field over a column, each layer
// weighted by its thickness and the area of its sphere relative to the planet's surface.
struct compute_column_integral_kernel {
  static constexpr const char* name = "compute_column_integral";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_READ, W3),                                // in_field
                                              field(GH_REAL, GH_READ, W3),                                // height_w3
                                              field(GH_REAL, GH_READ, Wtheta),                            // height_wth
                                              field(GH_REAL, GH_READWRITE, ANY_DISCONTINUOUS_SPACE(1)),   // tot_col_field
                                              scalar(GH_REAL, GH_READ));                                  // radius
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::in<>& in_field, const psy::in<>& height_w3,
                               const psy::in<>& height_wth, const psy::inout<>& tot_col_field, const r_def radius) const {
    tot_col_field(0, 0) = 0.0;
    for (int k = 0; k < col.nlayers; ++k) {
      const r_def dz_wth = height_wth(0, k + 1) - height_wth(0, k);
      const r_def r2_over_radius2 = ((radius + height_w3(0, k)) * (radius + height_w3(0, k))) / (radius * radius);
      const r_def in_field_adj = (in_field(0, k) * dz_wth) * r2_over_radius2;
      tot_col_field(0, 0) = tot_col_field(0, 0) + in_field_adj;
    }
  }
};

}  // namespace gungho_model::encorr
