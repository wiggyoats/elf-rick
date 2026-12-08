// Kernels of the external-forcing algorithms in column_physics.cpp (horiz_mean_alg,
// vertadvect_forcing_alg): each a functor carrying the Fortran kernel's metadata, with an
// operator() for one column, run by psy::invoke. Ports of the kernels named in each
// comment; see column_physics.cpp for the algorithms that call them. profile_interp_kernel,
// which both files use, is in gungho_model_kernels.hpp.
#pragma once

#include <Kokkos_Core.hpp>

#include "infrastructure/constants.hpp"
#include "infrastructure/kernel.hpp"

namespace gungho_model::forcing {

using lfric::r_def;
namespace psy = lfric::psy;
using psy::ANY_DISCONTINUOUS_SPACE;
using psy::CELL_COLUMN;
using psy::GH_INTEGER;
using psy::GH_READ;
using psy::GH_READWRITE;
using psy::GH_REAL;
using psy::GH_WRITE;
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

}  // namespace gungho_model::forcing
