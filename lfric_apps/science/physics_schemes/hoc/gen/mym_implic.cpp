// mym_implic (HoC boundary layer and Smith cloud), ported from the preprocessed Fortran by hoc/f2c/f2c.py
#include "science/physics_schemes/hoc/gen/mym_implic.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/atm_fields_bounds_mod.hpp"

namespace lfric::physics::hoc {

// mym_implic (mym_implic.f90 lines 37-108)
void mym_implic(int levels, int kst, int ken, double* aa_p, double* bb_p, double* cc_p, double* qq_p) {
  using atm_fields_bounds_mod::pdims;
  V3<double> aa{aa_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, (levels)};
  V3<double> bb{bb_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, (levels)};
  V3<double> cc{cc_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, (levels)};
  V3<double> qq{qq_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, (levels)};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "MYM_IMPLIC";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = (kst + 1); const int _s2 = (-1);
  for (k = ken; _s2 > 0 ? k <= _e1 : k >= _e1; k += _s2) {
    { const int _e3 = pdims.j_end;
    for (j = pdims.j_start; j <= _e3; ++j) {
      { const int _e4 = pdims.i_end;
      for (i = pdims.i_start; i <= _e4; ++i) {
        aa(i, j, k) = (aa(i, j, k) / bb(i, j, k));
        qq(i, j, k) = (qq(i, j, k) / bb(i, j, k));
        bb(i, j, (k - 1)) = (bb(i, j, (k - 1)) - (cc(i, j, (k - 1)) * aa(i, j, k)));
        qq(i, j, (k - 1)) = (qq(i, j, (k - 1)) - (cc(i, j, (k - 1)) * qq(i, j, k)));
      } }
    } }
  } }
  { const int _e5 = pdims.j_end;
  for (j = pdims.j_start; j <= _e5; ++j) {
    { const int _e6 = pdims.i_end;
    for (i = pdims.i_start; i <= _e6; ++i) {
      qq(i, j, kst) = (qq(i, j, kst) / bb(i, j, kst));
    } }
  } }
  { const int _e7 = ken;
  for (k = (kst + 1); k <= _e7; ++k) {
    { const int _e8 = pdims.j_end;
    for (j = pdims.j_start; j <= _e8; ++j) {
      { const int _e9 = pdims.i_end;
      for (i = pdims.i_start; i <= _e9; ++i) {
        qq(i, j, k) = (qq(i, j, k) - (aa(i, j, k) * qq(i, j, (k - 1))));
      } }
    } }
  } }
  return;
}

}  // namespace lfric::physics::hoc
