// heat_con (JULES jules/science/soil/heat_con_jls_mod.f90).
#include "physics/jules/heat_con_jls_mod.hpp"

#include <cmath>

#include "physics/fortran.hpp"
#include "physics/jules/modules/jules_snow_mod.hpp"
#include "physics/jules/modules/jules_soil_mod.hpp"

namespace lfric::physics {

void heat_con(int npnts, V1<double> hcon, V1<double> sthu, V1<double> sthf, V1<double> v_sat, V1<double> hcons) {
  using jules_soil_mod::hcair;
  using jules_soil_mod::hcice;
  using jules_soil_mod::hcwat;
  using jules_soil_mod::soilhc_method;
  constexpr double hcsat_max_allowed = 2.20, hcsat_min_allowed = 1.58, hcsat_gradient = 12.4, hcsat_intercept = 0.25;

  for (int i = 1; i <= npnts; ++i) {
    if (v_sat(i) > 0.0) {
      hcons(i) = hcon(i);
    } else {
      hcons(i) = jules_snow_mod::snow_hcon;
    }
  }

  if (soilhc_method == 1) {
    for (int i = 1; i <= npnts; ++i) {
      if (v_sat(i) > 0.0) {
        double thwat, thice;
        if (sthu(i) > 0.0) {
          thwat = v_sat(i) * sthu(i) / (sthu(i) + sthf(i));
        } else {
          thwat = 0.0;
        }
        if (sthf(i) > 0.0) {
          thice = v_sat(i) * sthf(i) / (sthu(i) + sthf(i));
        } else {
          thice = 0.0;
        }
        const double sth = sthu(i) + sthf(i);
        const double hcsat = hcon(i) * frpow(hcwat, thwat) * frpow(hcice, thice) / frpow(hcair, v_sat(i));
        hcons(i) = (hcsat - hcon(i)) * sth + hcon(i);
      }
    }
  }

  if (soilhc_method == 2) {
    for (int i = 1; i <= npnts; ++i) {
      if (v_sat(i) > 0.0) {
        double thice;
        if (sthf(i) > 0.0) {
          thice = v_sat(i) * sthf(i) / (sthu(i) + sthf(i));
        } else {
          thice = 0.0;
        }
        const double thwat = v_sat(i) - thice;
        const double sth = sthu(i) + sthf(i);
        double hcsat = hcsat_min_allowed + hcsat_gradient * (hcon(i) - hcsat_intercept);
        if (hcsat > hcsat_max_allowed) hcsat = hcsat_max_allowed;
        if (hcsat < hcsat_min_allowed) hcsat = hcsat_min_allowed;
        hcsat = hcsat * frpow(hcwat, thwat) * frpow(hcice, thice) / frpow(hcwat, v_sat(i));
        double ke;
        if (sth <= 0.1) {
          ke = 0.0;
        } else {
          ke = 1.0 + std::log10(sth);
        }
        hcons(i) = (hcsat - hcon(i)) * ke + hcon(i);
      }
    }
  }

  if (soilhc_method == 3) {
    for (int i = 1; i <= npnts; ++i) {
      if (v_sat(i) > 0.0) {
        double thice;
        if (sthf(i) > 0.0) {
          thice = v_sat(i) * sthf(i) / (sthu(i) + sthf(i));
        } else {
          thice = 0.0;
        }
        const double thwat = v_sat(i) - thice;
        const double sth = sthu(i) + sthf(i);
        double hcsat = (1.0 - 0.0134 * std::log(hcon(i))) / (-0.745 - std::log(hcon(i)));
        if (hcsat > hcsat_max_allowed) hcsat = hcsat_max_allowed;
        if (hcsat < 0.5) hcsat = 0.5;
        hcsat = hcsat * frpow(hcwat, thwat) * frpow(hcice, thice) / frpow(hcwat, v_sat(i));
        double ke;
        if (sth <= 0.1) {
          ke = 0.0;
        } else {
          ke = 1.0 + std::log10(sth);
        }
        hcons(i) = (hcsat - hcon(i)) * ke + hcon(i);
      }
    }
  }
}

}  // namespace lfric::physics
