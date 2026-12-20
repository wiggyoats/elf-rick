// frunoff (JULES jules/science/soil/frunoff_jls_mod.f90).
#include "physics/jules/frunoff_jls.hpp"

#include <cmath>
#include <limits>

#include "physics/fortran.hpp"
#include "physics/jules/modules/jules_surface_mod.hpp"
#include "physics/jules/modules/jules_surface_types_mod.hpp"

namespace lfric::physics {

void frunoff(int npnts, int surft_pts, int curr_surft, int nsurft, double timestep, V1<int> surft_index,
             V1<double> area, V1<double> can_cpy, V1<double> can_wcnt, V1<double> infil, V1<double> r,
             V1<double> frac, V1<double> surf_roff, V1<double> surf_roff_surft) {
  (void)npnts;
  (void)nsurft;
  surft_index.lo = 1;
  area.lo = 1;
  can_cpy.lo = 1;
  can_wcnt.lo = 1;
  infil.lo = 1;
  r.lo = 1;
  frac.lo = 1;
  surf_roff.lo = 1;
  surf_roff_surft.lo = 1;
  constexpr double eps = std::numeric_limits<double>::epsilon();
  const double smallestp = std::numeric_limits<double>::min();  // TINY(1.0)
  double aexp, aexp1, aexp2, cm, can_ratio;

  for (int j = 1; j <= surft_pts; ++j) {
    const int i = surft_index(j);
    double runoff = 0.0;
    if (r(i) > eps) {
      if (infil(i) * timestep <= can_wcnt(i) && can_cpy(i) > 0.0) {
        aexp = area(i) * can_cpy(i) / r(i);
        if (can_wcnt(i) > eps) {
          aexp1 = std::exp(-aexp * infil(i) / can_wcnt(i));
        } else {
          aexp1 = 0.0;
        }
        aexp2 = std::exp(-aexp / timestep);
        can_ratio = can_wcnt(i) / can_cpy(i);
        can_ratio = fmin2(can_ratio, 1.0);
        runoff = r(i) * (can_ratio * aexp1 + (1.0 - can_ratio) * aexp2);
      } else {
        cm = (can_cpy(i) - can_wcnt(i)) / timestep;
        cm = fmax2(cm, 0.0);
        if (area(i) * (infil(i) + cm) / r(i) < -std::log(smallestp)) {
          aexp = std::exp(-area(i) * (infil(i) + cm) / r(i));
        } else {
          aexp = 0.0;
        }
        runoff = r(i) * aexp;
      }
    }

    surf_roff_surft(i) = surf_roff_surft(i) + runoff;

    if (!(jules_surface_mod::l_flake_model && curr_surft == jules_surface_types_mod::lake)) {
      surf_roff(i) = surf_roff(i) + frac(i) * runoff;
    }
  }
}

}  // namespace lfric::physics
