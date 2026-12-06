// soil_hyd_wt (JULES jules/science/soil/soil_hyd_wt_mod.f90), l_wtrac_jls = .false.
#include "physics/jules/soil_hyd_wt_jls.hpp"

#include "physics/fortran.hpp"
#include "physics/jules/calc_zw_jls.hpp"

namespace lfric::physics {

void soil_hyd_wt(int npnts, int nshyd, int soil_pts, int curr_soilt, int nsoilt, double timestep,
                 bool stf_slow_runoff, bool l_top, V1<int> soil_index, V2<double> bexp, V1<double> fw,
                 V2<double> sathh, V2<double> smclsat, V1<double> smclsatzw, V2<double> v_sat, V2<double> w_flux,
                 V2<double> smcl, V1<double> surf_roff, V2<double> qbase_l, V1<double> smclzw, V1<double> zw,
                 V1<double> slow_runoff, V1<double> drain, V1<double> qbase, V1<double> sthzw,
                 V1<double> surf_roff_inc) {
  (void)curr_soilt;
  (void)nsoilt;

  if (l_top) {
    // Update the deep layer moisture and soil moisture fraction
    for (int j = 1; j <= soil_pts; ++j) {
      const int i = soil_index(j);
      smclzw(i) = smclzw(i) - (qbase_l(i, nshyd + 1) - w_flux(i, nshyd)) * timestep;
      sthzw(i) = smclzw(i) / smclsatzw(i);
    }

    // Calculate the water table depth
    calc_zw(npnts, nshyd, soil_pts, soil_index, bexp, sathh, smcl, smclzw, smclsat, smclsatzw, v_sat, zw);

    // Make sure the base flow is non-negative
    for (int j = 1; j <= soil_pts; ++j) {
      const int i = soil_index(j);
      qbase(i) = 0.0;
      for (int n = 1; n <= nshyd + 1; ++n) {
        qbase_l(i, n) = fmax2(qbase_l(i, n), 0.0);
        qbase(i) = qbase(i) + qbase_l(i, n);
      }
    }
  }

  if (stf_slow_runoff) {
    for (int i = 1; i <= npnts; ++i) {
      slow_runoff(i) = 0.0;
    }
    for (int j = 1; j <= soil_pts; ++j) {
      const int i = soil_index(j);
      if (l_top) {
        slow_runoff(i) = qbase(i);
      } else {
        slow_runoff(i) = w_flux(i, nshyd);
      }
      drain(i) = w_flux(i, nshyd);
    }
  }

  // Surface runoff
  for (int j = 1; j <= soil_pts; ++j) {
    const int i = soil_index(j);
    surf_roff(i) = surf_roff(i) + (fw(i) - w_flux(i, 0));
    surf_roff_inc(i) = fw(i) - w_flux(i, 0);
  }
}

}  // namespace lfric::physics
