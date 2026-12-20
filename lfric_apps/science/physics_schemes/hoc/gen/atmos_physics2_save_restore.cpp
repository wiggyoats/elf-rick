// atmos_physics2_save_restore (HoC boundary layer and Smith cloud), ported from the preprocessed Fortran by hoc/f2c/f2c.py
#include "science/physics_schemes/hoc/gen/atmos_physics2_save_restore.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"
#include "science/physics_schemes/um/modules/cv_run_mod.hpp"
#include "science/physics_schemes/um/modules/bl_option_mod.hpp"

namespace lfric::physics::hoc {

// ap2_init_conv_diag (atmos_physics2_save_restore.f90 lines 35-143)
void ap2_init_conv_diag(int rows, int row_length, int* ntml_p, int* ntpar_p, int* nlcl_p, lg* cumulus_p, lg* l_shallow_p, lg* l_mid_level_p, double* delthvu_p, double* ql_ad_p, double* zhpar_p, double* dzh_p, double* qcl_inv_top_p, double* zlcl_p, double* zlcl_uv_p, int* conv_type_p, lg* no_cumulus_p, double* w_max_p, double* w_copy_p, lg l_cape_opt_345) {
  using nlsizes_namelist_mod::model_levels;
  using cv_run_mod::cape_bottom;
  using cv_run_mod::cape_top;
  using bl_option_mod::zero;
  V2<int> ntml{ntml_p, 1, (row_length), 1, (rows)};
  V2<int> ntpar{ntpar_p, 1, (row_length), 1, (rows)};
  V2<int> nlcl{nlcl_p, 1, (row_length), 1, (rows)};
  V2<lg> cumulus{cumulus_p, 1, (row_length), 1, (rows)};
  V2<lg> l_shallow{l_shallow_p, 1, (row_length), 1, (rows)};
  V2<lg> l_mid_level{l_mid_level_p, 1, (row_length), 1, (rows)};
  V2<double> delthvu{delthvu_p, 1, (row_length), 1, (rows)};
  V2<double> ql_ad{ql_ad_p, 1, (row_length), 1, (rows)};
  V2<double> zhpar{zhpar_p, 1, (row_length), 1, (rows)};
  V2<double> dzh{dzh_p, 1, (row_length), 1, (rows)};
  V2<double> qcl_inv_top{qcl_inv_top_p, 1, (row_length), 1, (rows)};
  V2<double> zlcl{zlcl_p, 1, (row_length), 1, (rows)};
  V2<double> zlcl_uv{zlcl_uv_p, 1, (row_length), 1, (rows)};
  V2<int> conv_type{conv_type_p, 1, (row_length), 1, (rows)};
  V2<lg> no_cumulus{no_cumulus_p, 1, (row_length), 1, (rows)};
  V2<double> w_max{w_max_p, 1, (row_length), 1, (rows)};
  V3<double> w_copy{w_copy_p, 1, (row_length), 1, (rows), 0, (model_levels) - (0) + 1};
  const std::string routinename = "AP2_INIT_CONV_DIAG";
  const int zhook_in = 0;
  const int zhook_out = 1;
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = rows;
  for (j = 1; j <= _e1; ++j) {
    { const int _e2 = row_length;
    for (i = 1; i <= _e2; ++i) {
      ntml(i, j) = 1;
      ntpar(i, j) = 1;
      nlcl(i, j) = 1;
      cumulus(i, j) = false;
      no_cumulus(i, j) = false;
      l_shallow(i, j) = false;
      l_mid_level(i, j) = false;
      conv_type(i, j) = 0;
      delthvu(i, j) = zero;
      ql_ad(i, j) = zero;
      zhpar(i, j) = zero;
      dzh(i, j) = zero;
      qcl_inv_top(i, j) = zero;
      zlcl(i, j) = zero;
      zlcl_uv(i, j) = zero;
      w_max(i, j) = zero;
    } }
  } }
  if (l_cape_opt_345) {
    { const int _e3 = cape_top;
    for (k = cape_bottom; k <= _e3; ++k) {
      { const int _e4 = rows;
      for (j = 1; j <= _e4; ++j) {
        { const int _e5 = row_length;
        for (i = 1; i <= _e5; ++i) {
          w_max(i, j) = fmax2(w_max(i, j), w_copy(i, j, k));
        } }
      } }
    } }
  }
  return;
}

}  // namespace lfric::physics::hoc
