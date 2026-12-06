// darcy_ch (darcy_ch_mod.f90) and darcy_ic (darcy_ic_mod.f90).
#include "physics/jules/darcy_ch_jls.hpp"

#include <stdexcept>

#include "physics/fortran.hpp"
#include "physics/jules/hyd_con_ch_jls.hpp"
#include "physics/jules/modules/jules_soil_mod.hpp"

namespace lfric::physics {

void darcy_ch(int npnts, int soil_pts, double dz1, double dz2, V1<int> soil_index, V2<double> b, V1<double> ks,
              V2<double> sathh, V1<double> sthu1, V1<double> sthu2, V1<double> wflux, V1<double> dwflux_dsthu1,
              V1<double> dwflux_dsthu2) {
  const bool l_dpsids_dsdz = jules_soil_mod::l_dpsids_dsdz;
  A2<double> theta(1, npnts, 1, 2), psi(1, npnts, 1, 2), dpsi_dth(1, npnts, 1, 2);
  A1<double> thetak(1, npnts), k(1, npnts), dk_dthk(1, npnts), bk(1, npnts), dpsimdz(1, npnts);
  double dk_dth1, dk_dth2, pd, sathhm;

  for (int j = 1; j <= soil_pts; ++j) {
    const int i = soil_index(j);
    theta(i, 1) = sthu1(i);
    theta(i, 2) = sthu2(i);
  }

  for (int n = 1; n <= 2; ++n) {
    for (int j = 1; j <= soil_pts; ++j) {
      const int i = soil_index(j);
      if (theta(i, n) <= 0.01) {  // Prevent blow up for dry soil.
        psi(i, n) = sathh(i, n) / frpow(0.01, b(i, n));
        dpsi_dth(i, n) = 0.0;
      } else {
        psi(i, n) = sathh(i, n) / frpow(theta(i, n), b(i, n));
        dpsi_dth(i, n) = -(b(i, n) * psi(i, n)) / theta(i, n);
      }
    }
  }

  for (int j = 1; j <= soil_pts; ++j) {
    const int i = soil_index(j);
    thetak(i) = (dz2 * theta(i, 1) + dz1 * theta(i, 2)) / (dz2 + dz1);
    bk(i) = b(i, 1);
    if (l_dpsids_dsdz) {
      sathhm = (dz2 * sathh(i, 1) + dz1 * sathh(i, 2)) / (dz2 + dz1);
      if (thetak(i) < 0.01) {
        dpsimdz(i) = -(bk(i) * sathhm * frpow(0.01, -bk(i) - 1) * (theta(i, 2) - theta(i, 1)) * (2.0 / (dz2 + dz1)));
      } else {
        dpsimdz(i) =
            -(bk(i) * sathhm * frpow(thetak(i), -bk(i) - 1) * (theta(i, 2) - theta(i, 1)) * (2.0 / (dz2 + dz1)));
      }
    }
  }

  const double dthk_dth1 = dz2 / (dz1 + dz2);
  const double dthk_dth2 = dz1 / (dz2 + dz1);

  hyd_con_ch(npnts, soil_pts, soil_index, bk, ks, thetak, k, dk_dthk);

  for (int j = 1; j <= soil_pts; ++j) {
    const int i = soil_index(j);
    pd = (2.0 * (psi(i, 2) - psi(i, 1)) / (dz2 + dz1) + 1);
    wflux(i) = k(i) * pd;
    dk_dth1 = dk_dthk(i) * dthk_dth1;
    dk_dth2 = dk_dthk(i) * dthk_dth2;
    if (l_dpsids_dsdz) {
      dwflux_dsthu1(i) = dk_dth1 * (dpsimdz(i) + 1.0) - 2.0 * k(i) * dpsi_dth(i, 1) / (dz1 + dz2);
      dwflux_dsthu2(i) = dk_dth2 * (dpsimdz(i) + 1.0) + 2.0 * k(i) * dpsi_dth(i, 2) / (dz1 + dz2);
    } else {
      dwflux_dsthu1(i) = dk_dth1 * pd - 2.0 * k(i) * dpsi_dth(i, 1) / (dz1 + dz2);
      dwflux_dsthu2(i) = dk_dth2 * pd + 2.0 * k(i) * dpsi_dth(i, 2) / (dz1 + dz2);
    }
  }
}

void darcy_ic(int npnts, int soil_pts, double dz1, double dz2, V1<int> soil_index, V2<double> b, V1<double> ks,
              V2<double> sathh, V1<double> sthu1, V1<double> sthu2, V1<double> wflux, V1<double> dwflux_dsthu1,
              V1<double> dwflux_dsthu2) {
  if (jules_soil_mod::l_vg_soil) throw std::runtime_error("darcy_ic: l_vg_soil (darcy_vg) not ported");
  darcy_ch(npnts, soil_pts, dz1, dz2, soil_index, b, ks, sathh, sthu1, sthu2, wflux, dwflux_dsthu1,
           dwflux_dsthu2);
}

}  // namespace lfric::physics
