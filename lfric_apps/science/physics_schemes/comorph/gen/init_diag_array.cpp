// init_diag_array (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/init_diag_array.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/gen/init_zero.hpp"

namespace lfric::physics::cm {

// init_diag_array (init_diag_array.f90 lines 32-283)
void init_diag_array(diag_type& diag) {
  using comorph_constants_mod::nx_full;
  using comorph_constants_mod::ny_full;
  using comorph_constants_mod::k_bot_conv;
  using comorph_constants_mod::k_top_conv;
  const std::string routinename = "INIT_DIAG_ARRAY";
  [[maybe_unused]] int n_conv_types = uninit_value<int>();
  [[maybe_unused]] A1<int> lb(1, 5);
  [[maybe_unused]] A1<int> ub(1, 5);
  [[maybe_unused]] lg error_1 = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg error_2 = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg error_3 = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] int i_type = uninit_value<int>();
  [[maybe_unused]] int i_layr = uninit_value<int>();
  error_1 = false;
  error_2 = false;
  error_3 = false;
  if (diag.request.x_y) {
    if ((!(diag.field_2d.p != nullptr))) {
      error_1 = true;
    } else {
      for (int _i1 = 1; _i1 <= 2; ++_i1)
        lb(_i1) = diag.field_2d.lb(_i1 - (1) + 1);
      for (int _i2 = 1; _i2 <= 2; ++_i2)
        ub(_i2) = diag.field_2d.ub(_i2 - (1) + 1);
      if ((!(((((lb(1) <= 1) && (ub(1) >= nx_full)) && (lb(2) <= 1)) && (ub(2) >= ny_full))))) {
        error_2 = true;
      } else {
        init_zero_2d(&lb(1), &ub(1), ptr(diag.field_2d));
      }
    }
  }
  if (diag.request.x_y_typ) {
    throw std::runtime_error("init_diag_array: lines 93-121 not ported (not run in the BOMEX reference)");
  }
  if (diag.request.x_y_lay_typ) {
    throw std::runtime_error("init_diag_array: lines 128-160 not ported (not run in the BOMEX reference)");
  }
  if (diag.request.x_y_z) {
    if ((!(diag.field_3d.p != nullptr))) {
      error_1 = true;
    } else {
      for (int _i3 = 1; _i3 <= 3; ++_i3)
        lb(_i3) = diag.field_3d.lb(_i3 - (1) + 1);
      for (int _i4 = 1; _i4 <= 3; ++_i4)
        ub(_i4) = diag.field_3d.ub(_i4 - (1) + 1);
      if ((!(((((((lb(1) <= 1) && (ub(1) >= nx_full)) && (lb(2) <= 1)) && (ub(2) >= ny_full)) && (lb(3) <= k_bot_conv)) && (ub(3) >= k_top_conv))))) {
        error_2 = true;
      } else {
        init_zero_3d(&lb(1), &ub(1), ptr(diag.field_3d));
      }
    }
  }
  if (diag.request.x_y_z_typ) {
    throw std::runtime_error("init_diag_array: lines 188-217 not ported (not run in the BOMEX reference)");
  }
  if (diag.request.x_y_z_lay_typ) {
    throw std::runtime_error("init_diag_array: lines 224-257 not ported (not run in the BOMEX reference)");
  }
  if (error_1) {
    throw std::runtime_error("init_diag_array: lines 262-265 not ported (not run in the BOMEX reference)");
  }
  if (error_2) {
    throw std::runtime_error("init_diag_array: lines 268-272 not ported (not run in the BOMEX reference)");
  }
  if (error_3) {
    throw std::runtime_error("init_diag_array: lines 275-279 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics::cm
