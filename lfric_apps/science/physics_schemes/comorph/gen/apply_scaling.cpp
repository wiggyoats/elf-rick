// apply_scaling (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/apply_scaling.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/res_source_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/cloudfracs_type_mod.hpp"

namespace lfric::physics::cm {

// apply_scaling (apply_scaling.f90 lines 29-123)
void apply_scaling(int n_conv_types, int n_conv_layers, int n_fields_tot, int n_points_any, int ij_first, int ij_last, float* draft_scaling_p, res_source_type* res_source_k_p) {
  using comorph_constants_mod::nx_full;
  using res_source_type_mod::n_res;
  using cloudfracs_type_mod::n_convcloud;
  V3<float> draft_scaling{draft_scaling_p, ij_first, (ij_last) - (ij_first) + 1, 1, (n_conv_types), 1, (n_conv_layers)};
  V2<res_source_type> res_source_k{res_source_k_p, 1, (n_conv_types), 1, (n_conv_layers)};
  [[maybe_unused]] A1<float> scaling_cmpr(1, n_points_any);
  [[maybe_unused]] int i_type = uninit_value<int>();
  [[maybe_unused]] int i_layr = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  { const int _e1 = n_conv_layers;
  for (i_layr = 1; i_layr <= _e1; ++i_layr) {
    { const int _e2 = n_conv_types;
    for (i_type = 1; i_type <= _e2; ++i_type) {
      if ((res_source_k(i_type, i_layr).cmpr.n_points > 0)) {
        { const int _e3 = res_source_k(i_type, i_layr).cmpr.n_points;
        for (ic = 1; ic <= _e3; ++ic) {
          i = res_source_k(i_type, i_layr).cmpr.index_i(ic);
          j = res_source_k(i_type, i_layr).cmpr.index_j(ic);
          scaling_cmpr(ic) = draft_scaling(((nx_full * ((j - 1))) + i), i_type, i_layr);
        } }
        { const int _e4 = n_res;
        for (i_field = 1; i_field <= _e4; ++i_field) {
          { const int _e5 = res_source_k(i_type, i_layr).cmpr.n_points;
          for (ic = 1; ic <= _e5; ++ic) {
            res_source_k(i_type, i_layr).res_super(ic, i_field) = (res_source_k(i_type, i_layr).res_super(ic, i_field) * scaling_cmpr(ic));
          } }
        } }
        { const int _e6 = n_fields_tot;
        for (i_field = 1; i_field <= _e6; ++i_field) {
          { const int _e7 = res_source_k(i_type, i_layr).cmpr.n_points;
          for (ic = 1; ic <= _e7; ++ic) {
            res_source_k(i_type, i_layr).fields_super(ic, i_field) = (res_source_k(i_type, i_layr).fields_super(ic, i_field) * scaling_cmpr(ic));
          } }
        } }
        if ((n_convcloud > 0)) {
          { const int _e8 = n_convcloud;
          for (i_field = 1; i_field <= _e8; ++i_field) {
            { const int _e9 = res_source_k(i_type, i_layr).cmpr.n_points;
            for (ic = 1; ic <= _e9; ++ic) {
              res_source_k(i_type, i_layr).convcloud_super(ic, i_field) = (res_source_k(i_type, i_layr).convcloud_super(ic, i_field) * scaling_cmpr(ic));
            } }
          } }
        }
      }
    } }
  } }
  return;
}

}  // namespace lfric::physics::cm
