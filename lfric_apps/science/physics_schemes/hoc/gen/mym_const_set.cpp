// mym_const_set (HoC boundary layer and Smith cloud), ported from the preprocessed Fortran by hoc/f2c/f2c.py
#include "science/physics_schemes/hoc/gen/mym_const_set.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/hoc/modules/mym_const_mod.hpp"
#include "science/physics_schemes/hoc/modules/mym_option_mod.hpp"

namespace lfric::physics::hoc {

// mym_const_set (mym_const_set.f90 lines 56-144)
void mym_const_set() {
  using mym_const_mod::g1;
  using mym_const_mod::b1;
  using mym_const_mod::b2;
  using mym_const_mod::c2;
  using mym_const_mod::c3;
  using mym_const_mod::c4;
  using mym_const_mod::c5;
  using mym_const_mod::pr;
  using mym_const_mod::a1;
  using mym_const_mod::c1;
  using mym_const_mod::a2;
  using mym_const_mod::g2;
  using mym_const_mod::a1_2;
  using mym_const_mod::rfc;
  using mym_const_mod::f1;
  using mym_const_mod::f2;
  using mym_const_mod::rf1;
  using mym_const_mod::rf2;
  using mym_const_mod::smc;
  using mym_const_mod::shc;
  using mym_const_mod::ri1;
  using mym_const_mod::ri2;
  using mym_const_mod::ri3;
  using mym_const_mod::ri4;
  using mym_const_mod::cc2;
  using mym_const_mod::cc3;
  using mym_const_mod::e1c;
  using mym_const_mod::e2c;
  using mym_const_mod::e3c;
  using mym_const_mod::e4c;
  using mym_const_mod::e5c;
  using mym_const_mod::my_alpha1;
  using mym_const_mod::my_alpha2;
  using mym_const_mod::my_alpha3;
  using mym_const_mod::my_alpha4;
  using mym_const_mod::elt_min;
  using mym_const_mod::one_third;
  using mym_const_mod::two_thirds;
  using mym_const_mod::coef_trbvar_diff_tke;
  using mym_const_mod::coef_trbvar_diff;
  using mym_const_mod::qke_max;
  using mym_const_mod::e_trb_max;
  using mym_option_mod::l_my3_improved_closure;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "MYM_CONST_SET";
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if (l_my3_improved_closure) {
    g1 = 0.235;
    b1 = 24.0;
    b2 = 15.0;
    c2 = 0.7;
    c3 = 0.323;
    c4 = 0.0;
    c5 = 0.2;
    pr = 0.74;
  } else {
    g1 = 0.222;
    b1 = 16.6;
    b2 = 10.1;
    c2 = 0.0;
    c3 = 0.0;
    c4 = 0.0;
    c5 = 0.0;
    pr = 0.80;
  }
  a1 = ((b1 * ((1.0 - (3.0 * g1)))) / 6.0);
  c1 = (g1 - (1.0 / (((3.0 * a1) * frpow(b1, ((1.0 / 3.0)))))));
  a2 = ((a1 * ((g1 - c1))) / ((g1 * pr)));
  g2 = (((b2 / b1) * ((1.0 - c3))) + (((2.0 * a1) / b1) * ((3.0 - (2.0 * c2)))));
  a1_2 = (a1 / a2);
  rfc = (g1 / ((g1 + g2)));
  f1 = (((b1 * ((g1 - c1))) + (((3.0 * a2) * ((1.0 - c2))) * ((1.0 - c5)))) + ((2.0 * a1) * ((3.0 - (2.0 * c2)))));
  f2 = ((b1 * ((g1 + g2))) - ((3.0 * a1) * ((1.0 - c2))));
  rf1 = ((b1 * ((g1 - c1))) / f1);
  rf2 = ((b1 * g1) / f2);
  smc = (((a1 / a2) * f1) / f2);
  shc = ((3.0 * a2) * ((g1 + g2)));
  ri1 = (0.5 / smc);
  ri2 = (rf1 * smc);
  ri3 = (((4.0 * rf2) * smc) - (2.0 * ri2));
  ri4 = fipow(ri2, 2);
  cc2 = (1.0 - c2);
  cc3 = (1.0 - c3);
  e1c = (((3.0 * a2) * b2) * cc3);
  e2c = (((9.0 * a1) * a2) * cc2);
  e3c = ((((9.0 * a2) * a2) * cc2) * ((1.0 - c5)));
  e4c = (((12.0 * a1) * a2) * cc2);
  e5c = ((6.0 * a1) * a1);
  my_alpha1 = 0.23;
  my_alpha2 = 1.0;
  my_alpha3 = 5.0;
  my_alpha4 = 100.0;
  elt_min = 20.0;
  one_third = (1.0 / 3.0);
  two_thirds = (2.0 / 3.0);
  coef_trbvar_diff_tke = 3.0;
  coef_trbvar_diff = 1.0;
  qke_max = 500.0;
  e_trb_max = (0.5 * qke_max);
  return;
}

}  // namespace lfric::physics::hoc
