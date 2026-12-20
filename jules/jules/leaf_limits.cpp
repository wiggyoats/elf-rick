// leaf_limits (JULES jules/science/surface/leaf_limits_mod.f90).
#include "physics/jules/leaf_limits.hpp"

#include <limits>
#include <stdexcept>

#include "physics/fortran.hpp"
#include "physics/jules/modules/jules_surface_mod.hpp"
#include "physics/jules/modules/jules_vegetation_mod.hpp"
#include "physics/jules/modules/pftparm_mod.hpp"

namespace lfric::physics {

void leaf_limits(int ft, int land_field, int pft_photo_model, int veg_pts, V1<int> veg_index, V1<double> acr,
                 V1<double> apar, V1<double> ca, V1<double> ccp, V1<double> dq, V1<double> fsmc, V1<double> /*je*/,
                 V1<double> kc, V1<double> /*km*/, V1<double> ko, V1<double> oa, V1<double> pstar, V1<double> vcmax,
                 int& clos_pts, int& open_pts, V1<int> clos_index, V1<int> open_index, V1<double> ci,
                 V1<double> wcarb, V1<double> wexpt, V1<double> wlite) {
  using namespace jules_vegetation_mod;
  if (stomata_model != stomata_jacobs) throw std::runtime_error("leaf_limits: stomata_model not ported");
  if (pft_photo_model != photo_collatz) throw std::runtime_error("leaf_limits: photo_farquhar not ported");
  constexpr double tiny = std::numeric_limits<double>::min();  // TINY(1.0e0)

  A1<int> l_closed(1, land_field);  // LOGICAL l_closed(land_field)
  const double f0 = pftparm::f0[ft - 1], dqcrit = pftparm::dqcrit[ft - 1], alpha = pftparm::alpha[ft - 1];

  // Required CO2 concentration inside the leaf and whether the stomata are closed
  for (int j = 1; j <= veg_pts; ++j) {
    const int l = veg_index(j);
    ci(l) = (ca(l) - ccp(l)) * f0 * (1.0 - dq(l) / dqcrit) + ccp(l);
    if (fsmc(l) == 0.0 || dq(l) >= dqcrit || apar(l) == 0.0) {
      l_closed(l) = 1;
    } else {
      l_closed(l) = 0;
    }
  }

  clos_pts = 0;
  open_pts = 0;
  for (int j = 1; j <= veg_pts; ++j) {
    const int l = veg_index(j);
    if (l_closed(l)) {
      clos_pts = clos_pts + 1;
      clos_index(clos_pts) = j;
    } else {
      open_pts = open_pts + 1;
      open_index(open_pts) = j;
    }
  }

  // photo_collatz
  if (pftparm::c3[ft - 1] == 1) {
    for (int j = 1; j <= open_pts; ++j) {
      const int l = veg_index(open_index(j));
      wcarb(l) = vcmax(l) * (ci(l) - ccp(l)) / (ci(l) + kc(l) * (1.0 + oa(l) / ko(l)));
      wlite(l) = alpha * acr(l) * (ci(l) - ccp(l)) / (ci(l) + 2.0 * ccp(l));
      wlite(l) = fmax2(wlite(l), tiny);
      wexpt(l) = jules_surface_mod::fwe_c3 * vcmax(l);
    }
  } else {
    for (int j = 1; j <= open_pts; ++j) {
      const int l = veg_index(open_index(j));
      wcarb(l) = vcmax(l);
      wlite(l) = alpha * acr(l);
      wlite(l) = fmax2(wlite(l), tiny);
      wexpt(l) = jules_surface_mod::fwe_c4 * vcmax(l) * ci(l) / pstar(l);
    }
  }
}

}  // namespace lfric::physics
