// mym_calcphi (HoC boundary layer and Smith cloud), ported from the preprocessed Fortran by hoc/f2c/f2c.py
#include "science/physics_schemes/hoc/gen/mym_calcphi.hpp"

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

// mym_calcphi (mym_calcphi.f90 lines 38-156)
void mym_calcphi(int bl_levels, double* z_tq_p, double* r_mosurf_p, double* pmz_p, double* phh_p) {
  using atm_fields_bounds_mod::tdims;
  using mym_const_mod::two_thirds;
  using mym_option_mod::businger;
  using mym_option_mod::bh1991;
  using mym_option_mod::my_lowest_pd_surf;
  using mym_option_mod::l_my_extra_level;
  V3<double> z_tq{z_tq_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V2<double> r_mosurf{r_mosurf_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1};
  V2<double> pmz{pmz_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1};
  V2<double> phh{phh_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1};
  const double bel_a = 1.0;
  const double bel_b = (2.0 / 3.0);
  const double bel_c = 5.0;
  const double bel_d = 0.35;
  const double my_zeta_max = 2.0;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "MYM_CALCPHI";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] double zeta = uninit_value<double>();
  [[maybe_unused]] double tmp = uninit_value<double>();
  [[maybe_unused]] A2<double> z_1(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if (l_my_extra_level) {
    throw std::runtime_error("mym_calcphi: lines 107-111 not ported (not run in the BOMEX reference)");
  } else {
    { const int _e1 = tdims.j_end;
    for (j = tdims.j_start; j <= _e1; ++j) {
      { const int _e2 = tdims.i_end;
      for (i = tdims.i_start; i <= _e2; ++i) {
        z_1(i, j) = z_tq(i, j, 1);
      } }
    } }
  }
  if ((my_lowest_pd_surf == businger)) {
    throw std::runtime_error("mym_calcphi: lines 121-133 not ported (not run in the BOMEX reference)");
  } else if ((my_lowest_pd_surf == bh1991)) {
    { const int _e3 = tdims.j_end;
    for (j = tdims.j_start; j <= _e3; ++j) {
      { const int _e4 = tdims.i_end;
      for (i = tdims.i_start; i <= _e4; ++i) {
        zeta = fmin2((z_1(i, j) * r_mosurf(i, j)), my_zeta_max);
        if ((zeta >= 0)) {
          tmp = ((bel_b * std::exp((-(bel_d * zeta)))) * ((((bel_d * zeta) - bel_c) - 1.0)));
          pmz(i, j) = (1.0 - (zeta * ((tmp - bel_a))));
          phh(i, j) = (1.0 - (zeta * ((tmp - std::sqrt((1.0 + ((two_thirds * bel_a) * zeta)))))));
        } else {
          tmp = std::sqrt((1.0 - (16.0 * zeta)));
          pmz(i, j) = (1.0 / std::sqrt(tmp));
          phh(i, j) = (1.0 / tmp);
        }
        pmz(i, j) = (pmz(i, j) - zeta);
      } }
    } }
  }
  return;
}

}  // namespace lfric::physics::hoc
