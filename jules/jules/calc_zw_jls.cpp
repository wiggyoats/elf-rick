// calc_zw (JULES jules/science/soil/calc_zw_jls_mod.f90).
#include "physics/jules/calc_zw_jls.hpp"

#include <cmath>

#include "physics/fortran.hpp"
#include "physics/jules/modules/jules_hydrology_mod.hpp"
#include "physics/jules/modules/jules_soil_mod.hpp"
#include "physics/um/modules/water_constants_mod.hpp"

namespace lfric::physics {

void calc_zw(int npnts, int nshyd, int soil_pts, V1<int> soil_index, V2<double> bexp, V2<double> sathh,
             V2<double> smcl, V1<double> smclzw, V2<double> smclsat, V1<double> smclsatzw, V2<double> v_sat,
             V1<double> zw) {
  (void)npnts;
  using water_constants_mod::rho_water;
  const double zw_max = jules_hydrology_mod::zw_max;
  constexpr int niter = 3;

  double zw_old, fn, dfn, zwest, smd;
  int nzw;
  A1<double> zdepth(0, nshyd + 1), psisat(1, nshyd);

  // Calculate the depths of the layer boundaries (the bottom of the deepest is zw_max).
  for (int n = 0; n <= nshyd + 1; ++n) zdepth(n) = 0.0;
  for (int n = 1; n <= nshyd; ++n) {
    zdepth(n) = zdepth(n - 1) + jules_soil_mod::dzsoil[n - 1];
  }
  zdepth(nshyd + 1) = zw_max;

  for (int j = 1; j <= soil_pts; ++j) {
    const int i = soil_index(j);
    zw_old = zw(i);

    // Total soil moisture deficit (m) down to the (zw_max) base of the deep layer
    smd = 0.0;
    for (int n = 1; n <= nshyd; ++n) {
      smd = smd + ((smclsat(i, n) - smcl(i, n)) / rho_water);
    }
    smd = smd + ((smclsatzw(i) - smclzw(i)) / rho_water);

    for (int n = 1; n <= nshyd; ++n) psisat(n) = -sathh(i, n);

    zwest = zw_old;
    for (int it = 1; it <= niter; ++it) {
      if (zwest < 0.0) {
        zwest = 0.0;
      }
      if (zwest > zw_max) {
        zwest = zw_max;
      }
      zw_old = zwest;
      zwest = zw_old;

      // Find the layer containing the water table estimate
      nzw = nshyd + 1;
      for (int nn = nshyd + 1; nn >= 1; --nn) {
        if (zwest <= zdepth(nn) && nn < nzw) {
          nzw = nn;
        }
      }
      nzw = nzw < nshyd ? nzw : nshyd;  // MIN(nshyd,nzw)

      fn = zwest * v_sat(i, nzw) - smd -
           v_sat(i, nzw) * bexp(i, nzw) / (bexp(i, nzw) - 1.0) * psisat(nzw) *
               (1.0 - frpow(1.0 - zwest / psisat(nzw), 1.0 - 1.0 / bexp(i, nzw)));
      dfn = v_sat(i, nzw) + v_sat(i, nzw) * frpow(1.0 - zwest / psisat(nzw), -1.0 / bexp(i, nzw));

      if (std::fabs(dfn) > 1.0e-10) {
        zwest = zwest - fn / dfn;
      }
      if (zwest < 0) {
        zwest = 0.0;
      }
      if (zwest > zw_max) {
        zwest = zw_max;
      }
    }  // iterations

    zw(i) = zwest;
    if (zw(i) < 0) {
      zw(i) = 0.0;
    }
    if (zw(i) > zw_max) {
      zw(i) = zw_max;
    }
  }
}

}  // namespace lfric::physics
