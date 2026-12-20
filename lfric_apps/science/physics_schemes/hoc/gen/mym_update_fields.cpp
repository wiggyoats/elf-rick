// mym_update_fields (HoC boundary layer and Smith cloud), ported from the preprocessed Fortran by hoc/f2c/f2c.py
#include "science/physics_schemes/hoc/gen/mym_update_fields.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/atm_fields_bounds_mod.hpp"
#include "science/physics_schemes/hoc/modules/mym_option_mod.hpp"
#include "science/physics_schemes/um/modules/timestep_mod.hpp"
#include "science/physics_schemes/hoc/gen/mym_diff_matcoef.hpp"
#include "science/physics_schemes/hoc/gen/mym_implic.hpp"

namespace lfric::physics::hoc {

// mym_update_fields (mym_update_fields.f90 lines 36-132)
void mym_update_fields(int bl_levels, double coef, double* z_uv_p, double* z_tq_p, double* dfm_p, double* prod_p, double* disp_coef_p, double* field_p) {
  using atm_fields_bounds_mod::pdims;
  using atm_fields_bounds_mod::pdims_l;
  using atm_fields_bounds_mod::tdims;
  using atm_fields_bounds_mod::tdims_s;
  using mym_option_mod::l_my_extra_level;
  using mym_option_mod::tke_levels;
  using timestep_mod::timestep;
  V3<double> z_uv{z_uv_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, ((bl_levels + 1))};
  V3<double> z_tq{z_tq_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> dfm{dfm_p, tdims_s.i_start, (tdims_s.i_end) - (tdims_s.i_start) + 1, tdims_s.j_start, (tdims_s.j_end) - (tdims_s.j_start) + 1, 1, (bl_levels)};
  V3<double> prod{prod_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  V3<double> disp_coef{disp_coef_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  V3<double> field{field_p, pdims_l.i_start, (pdims_l.i_end) - (pdims_l.i_start) + 1, pdims_l.j_start, (pdims_l.j_end) - (pdims_l.j_start) + 1, 1, (bl_levels)};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "MYM_UPDATE_FIELDS";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int k_start = uninit_value<int>();
  [[maybe_unused]] A3<double> aa(pdims.i_start, pdims.i_end, pdims.j_start, pdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> bb(pdims.i_start, pdims.i_end, pdims.j_start, pdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> cc(pdims.i_start, pdims.i_end, pdims.j_start, pdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> qq(pdims.i_start, pdims.i_end, pdims.j_start, pdims.j_end, 1, tke_levels);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  mym_diff_matcoef(bl_levels, coef, ptr(z_uv), ptr(z_tq), ptr(dfm), ptr(aa), ptr(bb), ptr(cc));
  if (l_my_extra_level) {
    k_start = 1;
  } else {
    k_start = 2;
  }
  { const int _e1 = tke_levels;
  for (k = k_start; k <= _e1; ++k) {
    { const int _e2 = pdims.j_end;
    for (j = pdims.j_start; j <= _e2; ++j) {
      { const int _e3 = pdims.i_end;
      for (i = pdims.i_start; i <= _e3; ++i) {
        aa(i, j, k) = (-(aa(i, j, k) * timestep));
        bb(i, j, k) = ((1.0 - (bb(i, j, k) * timestep)) + (timestep * disp_coef(i, j, k)));
        cc(i, j, k) = (-(cc(i, j, k) * timestep));
        qq(i, j, k) = (field(i, j, k) + (timestep * prod(i, j, k)));
      } }
    } }
  } }
  mym_implic(tke_levels, k_start, tke_levels, ptr(aa), ptr(bb), ptr(cc), ptr(qq));
  { const int _e4 = tke_levels;
  for (k = k_start; k <= _e4; ++k) {
    { const int _e5 = pdims.j_end;
    for (j = pdims.j_start; j <= _e5; ++j) {
      { const int _e6 = pdims.i_end;
      for (i = pdims.i_start; i <= _e6; ++i) {
        field(i, j, k) = qq(i, j, k);
      } }
    } }
  } }
  return;
}

}  // namespace lfric::physics::hoc
