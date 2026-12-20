// add_conv_cloud (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/add_conv_cloud.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/cloudfracs_type_mod.hpp"

namespace lfric::physics::cm {

// add_conv_cloud (add_conv_cloud.f90 lines 29-102)
void add_conv_cloud(int n_points, int n_conv_types, int n_conv_layers, int ij_first, int ij_last, int* index_ic_k_p, res_source_type* res_source_k_p, float* conv_cloud_p) {
  using comorph_constants_mod::nx_full;
  using cloudfracs_type_mod::n_convcloud;
  V1<int> index_ic_k{index_ic_k_p, ij_first};
  V2<res_source_type> res_source_k{res_source_k_p, 1, (n_conv_types), 1, (n_conv_layers)};
  V2<float> conv_cloud{conv_cloud_p, 1, (n_points), 1, (n_convcloud)};
  [[maybe_unused]] A1<int> ic_any(1, n_points);
  [[maybe_unused]] int i_type = uninit_value<int>();
  [[maybe_unused]] int i_layr = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int ij = uninit_value<int>();
  [[maybe_unused]] int ic = uninit_value<int>();
  { const int _e1 = n_conv_layers;
  for (i_layr = 1; i_layr <= _e1; ++i_layr) {
    { const int _e2 = n_conv_types;
    for (i_type = 1; i_type <= _e2; ++i_type) {
      if ((res_source_k(i_type, i_layr).cmpr.n_points > 0)) {
        { const int _e3 = res_source_k(i_type, i_layr).cmpr.n_points;
        for (ic = 1; ic <= _e3; ++ic) {
          i = res_source_k(i_type, i_layr).cmpr.index_i(ic);
          j = res_source_k(i_type, i_layr).cmpr.index_j(ic);
          ij = ((nx_full * ((j - 1))) + i);
          ic_any(ic) = index_ic_k(ij);
        } }
        { const int _e4 = n_convcloud;
        for (i_field = 1; i_field <= _e4; ++i_field) {
          { const int _e5 = res_source_k(i_type, i_layr).cmpr.n_points;
          for (ic = 1; ic <= _e5; ++ic) {
            conv_cloud(ic_any(ic), i_field) = (conv_cloud(ic_any(ic), i_field) + res_source_k(i_type, i_layr).convcloud_super(ic, i_field));
          } }
        } }
      }
    } }
  } }
  return;
}

}  // namespace lfric::physics::cm
