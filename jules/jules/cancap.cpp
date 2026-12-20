// cancap (JULES jules/science/surface/cancap_jls.f90).
#include "physics/jules/cancap.hpp"

#include <cmath>
#include <stdexcept>

#include "physics/fortran.hpp"
#include "physics/jules/modules/jules_surface_mod.hpp"
#include "physics/jules/modules/jules_surface_types_mod.hpp"
#include "physics/jules/modules/jules_vegetation_mod.hpp"
#include "physics/jules/modules/pftparm_mod.hpp"

namespace lfric::physics {

void cancap(int land_pts, int veg_pts, V1<int> veg_index, int can_model, int ft, V1<double> ht, V1<double> lai,
            V1<double> canhc, V1<double> vfrac) {
  using namespace jules_vegetation_mod;
  if (l_red) throw std::runtime_error("cancap: l_red not ported");
  if (l_crop) throw std::runtime_error("cancap: l_crop not ported");
  constexpr double canhc_max = 1.15e5;
  const int i = ft - 1;
  A1<double> lai_bal(1, land_pts);

  for (int j = 1; j <= veg_pts; ++j) {
    const int l = veg_index(j);
    canhc(l) = 0.0;
    vfrac(l) = 0.0;
  }

  if (can_model == 2) {
    // Radiative canopy with no heat capacity
    for (int j = 1; j <= veg_pts; ++j) {
      const int l = veg_index(j);
      canhc(l) = 0.0;
      vfrac(l) = 1.0 - std::exp(-pftparm::kext[i] * lai(l));
    }
  } else if (can_model == 3 || can_model == 4) {
    // Heat capacity from the leaf and wood carbon
    for (int j = 1; j <= veg_pts; ++j) {
      const int l = veg_index(j);
      double leaf, wood;
      lai_bal(l) = frpow(pftparm::a_ws[i] * pftparm::eta_sl[i] * ht(l) / pftparm::a_wl[i],
                         1.0 / (pftparm::b_wl[i] - 1));
      if (l_trait_phys) {
        leaf = jules_surface_mod::cmass * pftparm::lma[i] * lai_bal(l);
      } else {
        leaf = pftparm::sigl[i] * lai_bal(l);
      }
      wood = pftparm::a_wl[i] * frpow(lai_bal(l), pftparm::b_wl[i]);
      canhc(l) = jules_surface_mod::hleaf * leaf + jules_surface_mod::hwood * wood;
      if (l_limit_canhc && canhc(l) > canhc_max) {
        canhc(l) = canhc_max;
      }
      vfrac(l) = 1.0 - std::exp(-pftparm::kext[i] * lai(l));
    }
  }
}

}  // namespace lfric::physics
