// cfl_limit_scaling (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/cfl_limit_scaling.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"

namespace lfric::physics::cm {

// cfl_limit_scaling (cfl_limit_scaling.f90 lines 31-101)
void cfl_limit_scaling(int n_conv_types, int n_conv_layers, int n_points_any, float* cfl_scaling_k_p, res_source_type* res_source_k_p, int ij_first, int ij_last, int* index_ic_k_p, float* draft_cfl_scaling_p) {
  using comorph_constants_mod::nx_full;
  V1<float> cfl_scaling_k{cfl_scaling_k_p, 1};
  V2<res_source_type> res_source_k{res_source_k_p, 1, (n_conv_types), 1, (n_conv_layers)};
  V1<int> index_ic_k{index_ic_k_p, ij_first};
  V3<float> draft_cfl_scaling{draft_cfl_scaling_p, ij_first, (ij_last) - (ij_first) + 1, 1, (n_conv_types), 1, (n_conv_layers)};
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int ij = uninit_value<int>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  [[maybe_unused]] int i_type = uninit_value<int>();
  [[maybe_unused]] int i_layr = uninit_value<int>();
  { const int _e1 = n_conv_layers;
  for (i_layr = 1; i_layr <= _e1; ++i_layr) {
    { const int _e2 = n_conv_types;
    for (i_type = 1; i_type <= _e2; ++i_type) {
      if ((res_source_k(i_type, i_layr).cmpr.n_points > 0)) {
        { const int _e3 = res_source_k(i_type, i_layr).cmpr.n_points;
        for (ic2 = 1; ic2 <= _e3; ++ic2) {
          i = res_source_k(i_type, i_layr).cmpr.index_i(ic2);
          j = res_source_k(i_type, i_layr).cmpr.index_j(ic2);
          ij = ((nx_full * ((j - 1))) + i);
          ic = index_ic_k(ij);
          draft_cfl_scaling(ij, i_type, i_layr) = fmin2(draft_cfl_scaling(ij, i_type, i_layr), cfl_scaling_k(ic));
        } }
      }
    } }
  } }
  return;
}

}  // namespace lfric::physics::cm
