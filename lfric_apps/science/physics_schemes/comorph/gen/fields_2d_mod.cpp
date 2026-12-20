// fields_2d_mod (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/fields_2d_mod.hpp"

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

// fields_2d_set_addresses (fields_2d_mod.f90 lines 71-108)
void fields_2d_set_addresses() {
  using comorph_constants_mod::l_calc_cape;
  using comorph_constants_mod::l_calc_mfw_cape;
  using comorph_constants_mod::l_calc_ccb_cct;
  using fields_2d_mod::l_init_fields_2d_mod;
  using fields_2d_mod::n_fields_2d;
  using fields_2d_mod::i_cape;
  using fields_2d_mod::i_int_m_dz;
  using fields_2d_mod::i_m_ref;
  using fields_2d_mod::i_mfw_cape;
  l_init_fields_2d_mod = true;
  if (l_calc_cape) {
    i_cape = (n_fields_2d + 1);
    n_fields_2d = (n_fields_2d + 1);
  }
  if (l_calc_mfw_cape) {
    i_int_m_dz = (n_fields_2d + 1);
    i_m_ref = (n_fields_2d + 2);
    i_mfw_cape = (n_fields_2d + 3);
    n_fields_2d = (n_fields_2d + 3);
  }
  if (l_calc_ccb_cct) {
    throw std::runtime_error("fields_2d_set_addresses: lines 98-104 not ported (not run in the BOMEX reference)");
  }
  return;
}

// fields_2d_scaling (fields_2d_mod.f90 lines 114-174)
void fields_2d_scaling(int ij_first, int ij_last, int n_conv_types, int n_conv_layers, float* closure_scaling_p, float* fields_2d_p) {
  using fields_2d_mod::n_fields_2d;
  using fields_2d_mod::i_int_m_dz;
  using fields_2d_mod::i_m_ref;
  using fields_2d_mod::i_ccb_area;
  using fields_2d_mod::i_ccb_massflux_d;
  V3<float> closure_scaling{closure_scaling_p, ij_first, (ij_last) - (ij_first) + 1, 1, (n_conv_types), 1, (n_conv_layers)};
  V4<float> fields_2d{fields_2d_p, ij_first, (ij_last) - (ij_first) + 1, 1, (n_fields_2d), 1, (n_conv_types), 1, (n_conv_layers)};
  [[maybe_unused]] int ij = uninit_value<int>();
  [[maybe_unused]] int i_type = uninit_value<int>();
  [[maybe_unused]] int i_layr = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  { const int _e1 = n_fields_2d;
  for (i_field = 1; i_field <= _e1; ++i_field) {
    if (((((i_field == i_int_m_dz) || (i_field == i_m_ref)) || (i_field == i_ccb_area)) || (i_field == i_ccb_massflux_d))) {
      { const int _e2 = n_conv_layers;
      for (i_layr = 1; i_layr <= _e2; ++i_layr) {
        { const int _e3 = n_conv_types;
        for (i_type = 1; i_type <= _e3; ++i_type) {
          { const int _e4 = ij_last;
          for (ij = ij_first; ij <= _e4; ++ij) {
            fields_2d(ij, i_field, i_type, i_layr) = (fields_2d(ij, i_field, i_type, i_layr) * closure_scaling(ij, i_type, i_layr));
          } }
        } }
      } }
    }
  } }
  return;
}

}  // namespace lfric::physics::cm
