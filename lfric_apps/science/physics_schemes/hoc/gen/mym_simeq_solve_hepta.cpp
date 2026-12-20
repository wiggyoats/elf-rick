// mym_simeq_solve_hepta (HoC boundary layer and Smith cloud), ported from the preprocessed Fortran by hoc/f2c/f2c.py
#include "science/physics_schemes/hoc/gen/mym_simeq_solve_hepta.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/bl_option_mod.hpp"
#include "science/physics_schemes/hoc/modules/mym_option_mod.hpp"

namespace lfric::physics::hoc {

// mym_simeq_solve_hepta (mym_simeq_solve_hepta.f90 lines 36-133)
void mym_simeq_solve_hepta(double* dd_p, double* ee_p, double* ff_p, double* gg_p, double* aa_p, double* bb_p, double* cc_p, double* qq_p) {
  using bl_option_mod::one;
  using mym_option_mod::tke_levels;
  V1<double> dd{dd_p, 1};
  V1<double> ee{ee_p, 1};
  V1<double> ff{ff_p, 1};
  V1<double> gg{gg_p, 1};
  V1<double> aa{aa_p, 1};
  V1<double> bb{bb_p, 1};
  V1<double> cc{cc_p, 1};
  V1<double> qq{qq_p, 1};
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] double ddk = uninit_value<double>();
  [[maybe_unused]] double rddk = uninit_value<double>();
  [[maybe_unused]] double fac1 = uninit_value<double>();
  [[maybe_unused]] double fac2 = uninit_value<double>();
  [[maybe_unused]] double fac3 = uninit_value<double>();
  k = (3 * tke_levels);
  rddk = (one / dd(k));
  aa(k) = (aa(k) * rddk);
  bb(k) = (bb(k) * rddk);
  cc(k) = (cc(k) * rddk);
  qq(k) = (qq(k) * rddk);
  k = ((3 * tke_levels) - 1);
  fac1 = ee(k);
  ddk = (dd(k) - (fac1 * cc((k + 1))));
  rddk = (one / ddk);
  aa(k) = (aa(k) * rddk);
  bb(k) = (((bb(k) - (fac1 * aa((k + 1))))) * rddk);
  cc(k) = (((cc(k) - (fac1 * bb((k + 1))))) * rddk);
  qq(k) = (((qq(k) - (fac1 * qq((k + 1))))) * rddk);
  k = ((3 * tke_levels) - 2);
  fac2 = ff(k);
  fac1 = (ee(k) - (fac2 * cc((k + 2))));
  ddk = ((dd(k) - (fac1 * cc((k + 1)))) - (fac2 * bb((k + 2))));
  rddk = (one / ddk);
  aa(k) = (aa(k) * rddk);
  bb(k) = (((bb(k) - (fac1 * aa((k + 1))))) * rddk);
  cc(k) = ((((cc(k) - (fac1 * bb((k + 1)))) - (fac2 * aa((k + 2))))) * rddk);
  qq(k) = ((((qq(k) - (fac1 * qq((k + 1)))) - (fac2 * qq((k + 2))))) * rddk);
  { const int _e1 = 4; const int _s2 = (-1);
  for (k = ((3 * tke_levels) - 3); _s2 > 0 ? k <= _e1 : k >= _e1; k += _s2) {
    fac3 = gg(k);
    fac2 = (ff(k) - (fac3 * cc((k + 3))));
    fac1 = ((ee(k) - (fac2 * cc((k + 2)))) - (fac3 * bb((k + 3))));
    ddk = (((dd(k) - (fac1 * cc((k + 1)))) - (fac2 * bb((k + 2)))) - (fac3 * aa((k + 3))));
    rddk = (one / ddk);
    aa(k) = (aa(k) * rddk);
    bb(k) = (((bb(k) - (fac1 * aa((k + 1))))) * rddk);
    cc(k) = ((((cc(k) - (fac1 * bb((k + 1)))) - (fac2 * aa((k + 2))))) * rddk);
    qq(k) = (((((qq(k) - (fac1 * qq((k + 1)))) - (fac2 * qq((k + 2)))) - (fac3 * qq((k + 3))))) * rddk);
  } }
  k = 3;
  fac3 = gg(k);
  fac2 = (ff(k) - (fac3 * cc((k + 3))));
  fac1 = ((ee(k) - (fac2 * cc((k + 2)))) - (fac3 * bb((k + 3))));
  ddk = (((dd(k) - (fac1 * cc((k + 1)))) - (fac2 * bb((k + 2)))) - (fac3 * aa((k + 3))));
  rddk = (one / ddk);
  bb(k) = (((bb(k) - (fac1 * aa((k + 1))))) * rddk);
  cc(k) = ((((cc(k) - (fac1 * bb((k + 1)))) - (fac2 * aa((k + 2))))) * rddk);
  qq(k) = (((((qq(k) - (fac1 * qq((k + 1)))) - (fac2 * qq((k + 2)))) - (fac3 * qq((k + 3))))) * rddk);
  k = 2;
  fac3 = gg(k);
  fac2 = (ff(k) - (fac3 * cc((k + 3))));
  fac1 = ((ee(k) - (fac2 * cc((k + 2)))) - (fac3 * bb((k + 3))));
  ddk = (((dd(k) - (fac1 * cc((k + 1)))) - (fac2 * bb((k + 2)))) - (fac3 * aa((k + 3))));
  rddk = (one / ddk);
  cc(k) = ((((cc(k) - (fac1 * bb((k + 1)))) - (fac2 * aa((k + 2))))) * rddk);
  qq(k) = (((((qq(k) - (fac1 * qq((k + 1)))) - (fac2 * qq((k + 2)))) - (fac3 * qq((k + 3))))) * rddk);
  k = 1;
  fac3 = gg(k);
  fac2 = (ff(k) - (fac3 * cc((k + 3))));
  fac1 = ((ee(k) - (fac2 * cc((k + 2)))) - (fac3 * bb((k + 3))));
  ddk = (((dd(k) - (fac1 * cc((k + 1)))) - (fac2 * bb((k + 2)))) - (fac3 * aa((k + 3))));
  rddk = (one / ddk);
  qq(k) = (((((qq(k) - (fac1 * qq((k + 1)))) - (fac2 * qq((k + 2)))) - (fac3 * qq((k + 3))))) * rddk);
  k = 2;
  qq(k) = (qq(k) - (cc(k) * qq((k - 1))));
  k = 3;
  qq(k) = ((qq(k) - (cc(k) * qq((k - 1)))) - (bb(k) * qq((k - 2))));
  { const int _e3 = (3 * tke_levels);
  for (k = 4; k <= _e3; ++k) {
    qq(k) = (((qq(k) - (cc(k) * qq((k - 1)))) - (bb(k) * qq((k - 2)))) - (aa(k) * qq((k - 3))));
  } }
  return;
}

}  // namespace lfric::physics::hoc
