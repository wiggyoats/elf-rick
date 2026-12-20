// calc_sum_massflux (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/calc_sum_massflux.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/parcel_type_mod.hpp"

namespace lfric::physics::cm {

// calc_sum_massflux (calc_sum_massflux.f90 lines 34-88)
void calc_sum_massflux(int n_conv_types, int n_conv_layers, int ij_first, int ij_last, parcel_type* par_conv_p, float* sum_massflux_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::nx_full;
  using parcel_type_mod::i_massflux_d;
  V2<parcel_type> par_conv{par_conv_p, 1, (n_conv_types), 1, (n_conv_layers)};
  V1<float> sum_massflux{sum_massflux_p, ij_first};
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int ij = uninit_value<int>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i_type = uninit_value<int>();
  [[maybe_unused]] int i_layr = uninit_value<int>();
  { const int _e1 = ij_last;
  for (ij = ij_first; ij <= _e1; ++ij) {
    sum_massflux(ij) = zero;
  } }
  { const int _e2 = n_conv_layers;
  for (i_layr = 1; i_layr <= _e2; ++i_layr) {
    { const int _e3 = n_conv_types;
    for (i_type = 1; i_type <= _e3; ++i_type) {
      if ((par_conv(i_type, i_layr).cmpr.n_points > 0)) {
        { const int _e4 = par_conv(i_type, i_layr).cmpr.n_points;
        for (ic = 1; ic <= _e4; ++ic) {
          i = par_conv(i_type, i_layr).cmpr.index_i(ic);
          j = par_conv(i_type, i_layr).cmpr.index_j(ic);
          ij = ((nx_full * ((j - 1))) + i);
          sum_massflux(ij) = (sum_massflux(ij) + par_conv(i_type, i_layr).par_super(ic, i_massflux_d));
        } }
      }
    } }
  } }
  return;
}

}  // namespace lfric::physics::cm
