// photol_calc_ozonecol_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/photol_calc_ozonecol_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics::uk {

// photol_calc_ozonecol (photol_calc_ozonecol_mod.f90 lines 57-160)
void photol_calc_ozonecol(int* error_code_ptr, int row_length, int rows, int model_levels, double z_top_of_model, double* p_layer_boundaries_p, double* p_layer_centres_p, double* ozone_vmr_p, double* ozonecol_p, std::string* error_message_p, std::string* error_routine_p) {
  V3<double> p_layer_boundaries{p_layer_boundaries_p, 1, (row_length), 1, (rows), 0, (model_levels) - (0) + 1};
  V3<double> p_layer_centres{p_layer_centres_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> ozone_vmr{ozone_vmr_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> ozonecol{ozonecol_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  const double ozcol_39km = 5.0e17;
  const double ozcol_41km = 4.8e17;
  const double ozcol_85km = 6.7e13;
  const double colfac = 2.117e20;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "PHOTOL_CALC_OZONECOL";
  [[maybe_unused]] int l = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  (*error_code_ptr) = 0;
  if ((error_message_p != nullptr)) (*error_message_p) = "";
  if ((error_routine_p != nullptr)) (*error_routine_p) = "";
  for (int _i3 = 1; _i3 <= model_levels; ++_i3)
    for (int _i2 = 1; _i2 <= rows; ++_i2)
      for (int _i1 = 1; _i1 <= row_length; ++_i1)
        ozonecol(_i1, _i2, _i3) = 0.0;
  { const int _e4 = 1; const int _s5 = (-1);
  for (l = (model_levels - 1); _s5 > 0 ? l <= _e4 : l >= _e4; l += _s5) {
    for (int _i7 = 1; _i7 <= rows; ++_i7)
      for (int _i6 = 1; _i6 <= row_length; ++_i6)
        ozonecol(_i6, _i7, l) = (ozonecol(_i6, _i7, (l + 1)) + ((ozone_vmr(_i6, _i7, (l + 1)) * ((p_layer_boundaries(_i6, _i7, l) - p_layer_boundaries(_i6, _i7, (l + 1))))) * colfac));
  } }
  { const int _e8 = (model_levels - 1);
  for (l = 1; l <= _e8; ++l) {
    for (int _i10 = 1; _i10 <= rows; ++_i10)
      for (int _i9 = 1; _i9 <= row_length; ++_i9)
        ozonecol(_i9, _i10, l) = (ozonecol(_i9, _i10, l) + ((ozone_vmr(_i9, _i10, model_levels) * ((p_layer_centres(_i9, _i10, model_levels) - p_layer_boundaries(_i9, _i10, model_levels)))) * colfac));
  } }
  if (((z_top_of_model > 38000.0) && (z_top_of_model < 40500.0))) {
    for (int _i13 = 1; _i13 <= model_levels; ++_i13)
      for (int _i12 = 1; _i12 <= rows; ++_i12)
        for (int _i11 = 1; _i11 <= row_length; ++_i11)
          ozonecol(_i11, _i12, _i13) = (ozonecol(_i11, _i12, _i13) + ozcol_39km);
  } else if (((z_top_of_model > 40500.0) && (z_top_of_model < 42000.0))) {
    for (int _i16 = 1; _i16 <= model_levels; ++_i16)
      for (int _i15 = 1; _i15 <= rows; ++_i15)
        for (int _i14 = 1; _i14 <= row_length; ++_i14)
          ozonecol(_i14, _i15, _i16) = (ozonecol(_i14, _i15, _i16) + ozcol_41km);
  } else if (((z_top_of_model > 77000.0) && (z_top_of_model < 85500.0))) {
    for (int _i19 = 1; _i19 <= model_levels; ++_i19)
      for (int _i18 = 1; _i18 <= rows; ++_i18)
        for (int _i17 = 1; _i17 <= row_length; ++_i17)
          ozonecol(_i17, _i18, _i19) = (ozonecol(_i17, _i18, _i19) + ozcol_85km);
  } else {
    throw std::runtime_error("photol_calc_ozonecol: lines 150-154 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics::uk
