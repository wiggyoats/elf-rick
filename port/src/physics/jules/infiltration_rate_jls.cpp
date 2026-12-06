// infiltration_rate (JULES jules/science/soil/infiltration_rate_mod.f90).
#include "physics/jules/infiltration_rate_jls.hpp"

#include "physics/jules/modules/jules_surface_mod.hpp"
#include "physics/jules/modules/jules_surface_types_mod.hpp"
#include "physics/jules/modules/nvegparm_mod.hpp"
#include "physics/jules/modules/pftparm_mod.hpp"

namespace lfric::physics {

void infiltration_rate(int land_pts, int nsurft, V1<int> surft_pts, V2<int> surft_index,
                       V2<double> satcon_soilt_sfc, V2<double> frac, V2<double> infil_surft) {
  (void)nsurft;
  const int npft = jules_surface_types_mod::npft;
  const int ntype = jules_surface_types_mod::ntype;
  const int nsoilt = satcon_soilt_sfc.n2 > 1 ? satcon_soilt_sfc.n2 : 1;
  int m;

  A1<double> infil(1, land_pts);
  A2<double> infil_t(1, land_pts, 1, ntype);

  for (int n = 1; n <= npft; ++n) {
    if (nsoilt == 1) {
      m = 1;
    } else {  // nsoilt == nsurft
      m = n;
    }
    for (int j = 1; j <= surft_pts(n); ++j) {
      const int l = surft_index(j, n);
      infil_t(l, n) = pftparm::infil_f[n - 1] * satcon_soilt_sfc(l, m);
    }
  }

  for (int n = npft + 1; n <= ntype; ++n) {
    if (nsoilt == 1) {
      m = 1;
    } else {  // nsoilt == nsurft
      m = n;
    }
    for (int j = 1; j <= surft_pts(n); ++j) {
      const int l = surft_index(j, n);
      infil_t(l, n) = nvegparm::infil_nvg[n - npft - 1] * satcon_soilt_sfc(l, m);
    }
  }

  if (jules_surface_mod::l_aggregate) {
    for (int l = 1; l <= land_pts; ++l) infil(l) = 0.0;
    for (int n = 1; n <= ntype; ++n) {
      for (int j = 1; j <= surft_pts(n); ++j) {
        const int l = surft_index(j, n);
        infil(l) = infil(l) + frac(l, n) * infil_t(l, n);
      }
    }
    for (int l = 1; l <= land_pts; ++l) {
      infil_surft(l, 1) = infil(l);
    }
  } else {
    for (int n = 1; n <= ntype; ++n) {
      for (int j = 1; j <= surft_pts(n); ++j) {
        const int l = surft_index(j, n);
        infil_surft(l, n) = infil_t(l, n);
      }
    }
  }
}

}  // namespace lfric::physics
