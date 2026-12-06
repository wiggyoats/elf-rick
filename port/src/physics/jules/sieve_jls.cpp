// sieve (JULES jules/science/soil/sieve_jls_mod.f90).
#include "physics/jules/sieve_jls.hpp"

#include <cmath>
#include <limits>

#include "physics/fortran.hpp"
#include "physics/jules/modules/jules_surface_mod.hpp"
#include "physics/jules/modules/jules_surface_types_mod.hpp"

namespace lfric::physics {

void sieve(int npnts, int surft_pts, int curr_surft, int nsurft, double timestep, V1<int> surft_index,
           V1<double> area, V1<double> can_cpy, V1<double> r, V1<double> frac, V1<double> can_wcnt,
           V1<double> tot_tfall, V1<double> tot_tfall_surft) {
  (void)npnts;
  (void)nsurft;
  surft_index.lo = 1;
  area.lo = 1;
  can_cpy.lo = 1;
  r.lo = 1;
  frac.lo = 1;
  can_wcnt.lo = 1;
  tot_tfall.lo = 1;
  tot_tfall_surft.lo = 1;
  const double smallestp = std::numeric_limits<double>::min();  // TINY(1.0)
  const double smallp = std::numeric_limits<double>::epsilon();  // EPSILON(r)

  for (int j = 1; j <= surft_pts; ++j) {
    const int i = surft_index(j);
    double tfall, aexp, can_ratio;
    if (can_cpy(i) > 0.0 && r(i) > smallp) {
      aexp = area(i) * can_cpy(i) / (r(i) * timestep);
      if (aexp < -std::log(smallestp)) {
        aexp = std::exp(-aexp);
      } else {
        aexp = 0.0;
      }

      can_ratio = can_wcnt(i) / can_cpy(i);

      can_ratio = fmin2(can_ratio, 1.0);
      tfall = r(i) * ((1.0 - can_ratio) * aexp + can_ratio);
    } else {
      tfall = r(i);
    }

    can_wcnt(i) = can_wcnt(i) + (r(i) - tfall) * timestep;

    if (!(jules_surface_mod::l_flake_model && curr_surft == jules_surface_types_mod::lake)) {
      tot_tfall(i) = tot_tfall(i) + frac(i) * tfall;
    }

    tot_tfall_surft(i) = tot_tfall_surft(i) + tfall;
  }
}

}  // namespace lfric::physics
