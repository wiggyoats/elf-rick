// mym_ex_flux_tq (HoC boundary layer and Smith cloud), ported from the preprocessed Fortran by hoc/f2c/f2c.py
#include "science/physics_schemes/hoc/gen/mym_ex_flux_tq.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/atm_fields_bounds_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"

namespace lfric::physics::hoc {

// mym_ex_flux_tq (mym_ex_flux_tq.f90 lines 36-154)
void mym_ex_flux_tq(int bl_levels, double* tl_p, double* qw_p, double* rhokh_p, double* rhogamt_p, double* rhogamq_p, double* rdz_p, double* ftl_p, double* fqw_p) {
  using atm_fields_bounds_mod::tdims;
  using atm_fields_bounds_mod::pdims;
  using planet_constants_mod::grcp;
  V3<double> tl{tl_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> qw{qw_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> rhokh{rhokh_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, (bl_levels)};
  V3<double> rhogamt{rhogamt_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 2, (bl_levels) - (2) + 1};
  V3<double> rhogamq{rhogamq_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 2, (bl_levels) - (2) + 1};
  V3<double> rdz{rdz_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> ftl{ftl_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, (bl_levels)};
  V3<double> fqw{fqw_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, (bl_levels)};
  const std::string routinename = "MYM_EX_FLUX_TQ";
  const int zhook_in = 0;
  const int zhook_out = 1;
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] A3<double> grad_ftl(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, bl_levels);
  [[maybe_unused]] A3<double> grad_fqw(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, bl_levels);
  [[maybe_unused]] A3<double> count_grad_ftl(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, bl_levels);
  [[maybe_unused]] A3<double> count_grad_fqw(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, bl_levels);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = bl_levels;
  for (k = 1; k <= _e1; ++k) {
    { const int _e2 = tdims.j_end;
    for (j = tdims.j_start; j <= _e2; ++j) {
      { const int _e3 = tdims.i_end;
      for (i = tdims.i_start; i <= _e3; ++i) {
        grad_ftl(i, j, k) = 0.0;
        grad_fqw(i, j, k) = 0.0;
        count_grad_ftl(i, j, k) = 0.0;
        count_grad_fqw(i, j, k) = 0.0;
      } }
    } }
  } }
  { const int _e4 = bl_levels;
  for (k = 2; k <= _e4; ++k) {
    { const int _e5 = tdims.j_end;
    for (j = tdims.j_start; j <= _e5; ++j) {
      { const int _e6 = tdims.i_end;
      for (i = tdims.i_start; i <= _e6; ++i) {
        grad_ftl(i, j, k) = (-(rhokh(i, j, k) * ((((((tl(i, j, k) - tl(i, j, (k - 1)))) * rdz(i, j, k))) + grcp))));
        grad_fqw(i, j, k) = (-((rhokh(i, j, k) * ((qw(i, j, k) - qw(i, j, (k - 1))))) * rdz(i, j, k)));
        count_grad_ftl(i, j, k) = (-rhogamt(i, j, k));
        count_grad_fqw(i, j, k) = (-rhogamq(i, j, k));
        ftl(i, j, k) = (grad_ftl(i, j, k) + count_grad_ftl(i, j, k));
        fqw(i, j, k) = (grad_fqw(i, j, k) + count_grad_fqw(i, j, k));
      } }
    } }
  } }
  return;
}

}  // namespace lfric::physics::hoc
