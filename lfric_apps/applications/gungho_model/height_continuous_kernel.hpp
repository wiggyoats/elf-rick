// sci_height_continuous_kernel (lfric_core science, geometry): shared by the
// initialisation of the heights of the continuous spaces (gungho_model.cpp) and
// the FFSL transport's W2 height (ffsl.cpp).
#pragma once

#include "infrastructure/constants.hpp"
#include "infrastructure/kernel.hpp"

namespace gungho_model::init {

using lfric::r_def;
namespace psy = lfric::psy;
using psy::ANY_SPACE;
using psy::CELL_COLUMN;
using psy::GH_BASIS;
using psy::GH_EVALUATOR;
using psy::GH_INC;
using psy::GH_INTEGER;
using psy::GH_READ;
using psy::GH_REAL;
using psy::field;
using psy::field_vector;
using psy::scalar;

// mesh_mod's geometry_spherical / finite_element_config's coord_system_xyz: any two values
// the algorithm and the kernel agree on.
inline constexpr int geometry_planar = 0, geometry_spherical = 1;
inline constexpr int coord_system_native = 0, coord_system_xyz = 1;

// height_continuous_kernel (core geometry): adds rmultiplicity * height at each node of a
// continuous space, so that the cells sharing a dof together give its height.
struct height_continuous_kernel {
  static constexpr const char* name = "height_continuous";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_INC, ANY_SPACE(1)),           // height
                                              field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(9)),  // chi
                                              field(GH_REAL, GH_READ, ANY_SPACE(1)),           // rmultiplicity
                                              scalar(GH_INTEGER, GH_READ),                     // geometry
                                              scalar(GH_INTEGER, GH_READ),                     // coord_system
                                              scalar(GH_REAL, GH_READ));                       // planet_radius
  static constexpr auto meta_funcs = psy::funcs(psy::func(ANY_SPACE(9), GH_BASIS));
  static constexpr auto gh_shape = GH_EVALUATOR;
  static constexpr auto operates_on = CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& height, const psy::in_vector<3>& chi,
                               const psy::in<>& rmultiplicity, const int geometry, const int coord_system,
                               const r_def planet_radius, const psy::Basis& basis_chi) const {
    const bool is_spherical_xyz = geometry == geometry_spherical && coord_system == coord_system_xyz;
    for (int df_h = 0; df_h < height.ndf(); ++df_h)
      for (int k = 0; k < col.nlayers; ++k) {
        if (is_spherical_xyz) {
          r_def coord_1 = 0.0, coord_2 = 0.0, coord_3 = 0.0;
          for (int df_chi = 0; df_chi < chi.ndf(); ++df_chi) {
            const r_def basis_val = basis_chi(0, df_chi, df_h);
            coord_1 = coord_1 + chi(0, df_chi, k) * basis_val;
            coord_2 = coord_2 + chi(1, df_chi, k) * basis_val;
            coord_3 = coord_3 + chi(2, df_chi, k) * basis_val;
          }
          const r_def coord_radius = psy::sqrt(coord_1 * coord_1 + coord_2 * coord_2 + coord_3 * coord_3);
          height(df_h, k) = height(df_h, k) + rmultiplicity(df_h, k) * (coord_radius - planet_radius);
        } else {
          for (int df_chi = 0; df_chi < chi.ndf(); ++df_chi) {
            const r_def basis_val = basis_chi(0, df_chi, df_h);
            height(df_h, k) = height(df_h, k) + rmultiplicity(df_h, k) * chi(2, df_chi, k) * basis_val;
          }
        }
      }
  }
};

}  // namespace gungho_model::init
