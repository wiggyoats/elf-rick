// normalise_integrals (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/normalise_integrals.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_2d_mod.hpp"

namespace lfric::physics::cm {

// normalise_integrals (normalise_integrals.f90 lines 31-89)
void normalise_integrals(int ij_first, int ij_last, int n_conv_types, int n_conv_layers, float* fields_2d_p) {
  using comorph_constants_mod::min_float;
  using fields_2d_mod::n_fields_2d;
  using fields_2d_mod::i_int_m_dz;
  using fields_2d_mod::i_m_ref;
  using fields_2d_mod::i_mfw_cape;
  V4<float> fields_2d{fields_2d_p, ij_first, (ij_last) - (ij_first) + 1, 1, (n_fields_2d), 1, (n_conv_types), 1, (n_conv_layers)};
  [[maybe_unused]] int ij = uninit_value<int>();
  [[maybe_unused]] int i_type = uninit_value<int>();
  [[maybe_unused]] int i_layr = uninit_value<int>();
  { const int _e1 = n_conv_layers;
  for (i_layr = 1; i_layr <= _e1; ++i_layr) {
    { const int _e2 = n_conv_types;
    for (i_type = 1; i_type <= _e2; ++i_type) {
      { const int _e3 = ij_last;
      for (ij = ij_first; ij <= _e3; ++ij) {
        fields_2d(ij, i_m_ref, i_type, i_layr) = (fields_2d(ij, i_m_ref, i_type, i_layr) / fmax2(fields_2d(ij, i_int_m_dz, i_type, i_layr), min_float));
        fields_2d(ij, i_mfw_cape, i_type, i_layr) = (fields_2d(ij, i_mfw_cape, i_type, i_layr) / fmax2(fields_2d(ij, i_m_ref, i_type, i_layr), min_float));
      } }
    } }
  } }
  return;
}

}  // namespace lfric::physics::cm
