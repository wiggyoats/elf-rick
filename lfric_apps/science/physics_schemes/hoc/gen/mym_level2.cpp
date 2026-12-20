// mym_level2 (HoC boundary layer and Smith cloud), ported from the preprocessed Fortran by hoc/f2c/f2c.py
#include "science/physics_schemes/hoc/gen/mym_level2.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/atm_fields_bounds_mod.hpp"
#include "science/physics_schemes/hoc/modules/mym_const_mod.hpp"
#include "science/physics_schemes/hoc/modules/mym_option_mod.hpp"

namespace lfric::physics::hoc {

// mym_level2 (mym_level2.f90 lines 56-154)
void mym_level2(int bl_levels, double* dbdz_p, double* dvdzm_p, double* gm_p, double* gh_p, double* sm_p, double* sh_p) {
  using atm_fields_bounds_mod::tdims;
  using mym_const_mod::ri1;
  using mym_const_mod::ri2;
  using mym_const_mod::ri3;
  using mym_const_mod::ri4;
  using mym_const_mod::rfc;
  using mym_const_mod::rf1;
  using mym_const_mod::rf2;
  using mym_const_mod::shc;
  using mym_const_mod::smc;
  using mym_option_mod::tke_levels;
  V3<double> dbdz{dbdz_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 2, (tke_levels) - (2) + 1};
  V3<double> dvdzm{dvdzm_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 2, (bl_levels) - (2) + 1};
  V3<double> gm{gm_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  V3<double> gh{gh_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  V3<double> sm{sm_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  V3<double> sh{sh_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  const double ri_max = 1.0e5;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "MYM_LEVEL2";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] double ri = uninit_value<double>();
  [[maybe_unused]] double rf = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = tke_levels;
  for (k = 2; k <= _e1; ++k) {
    { const int _e2 = tdims.j_end;
    for (j = tdims.j_start; j <= _e2; ++j) {
      { const int _e3 = tdims.i_end;
      for (i = tdims.i_start; i <= _e3; ++i) {
        gm(i, j, k) = (dvdzm(i, j, k) * dvdzm(i, j, k));
        gh(i, j, k) = (-dbdz(i, j, k));
        ri = (-(gh(i, j, k) / fmax2(gm(i, j, k), 1.0e-10)));
        ri = fmin2(ri, ri_max);
        rf = fmin2((ri1 * (((ri + ri2) - std::sqrt(((fipow(ri, 2) - (ri3 * ri)) + ri4))))), rfc);
        sh(i, j, k) = ((shc * ((rfc - rf))) / ((1.0 - rf)));
        sm(i, j, k) = (((smc * ((rf1 - rf))) / ((rf2 - rf))) * sh(i, j, k));
      } }
    } }
  } }
  { const int _e4 = tdims.j_end;
  for (j = tdims.j_start; j <= _e4; ++j) {
    { const int _e5 = tdims.i_end;
    for (i = tdims.i_start; i <= _e5; ++i) {
      gm(i, j, 1) = 0.0;
      gh(i, j, 1) = 0.0;
      sh(i, j, 1) = 0.0;
      sm(i, j, 1) = 0.0;
    } }
  } }
  return;
}

}  // namespace lfric::physics::hoc
