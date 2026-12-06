// ice_htc (JULES jules/science/soil/ice_htc_jls_mod.f90).
#include "physics/jules/ice_htc_jls.hpp"

#include "physics/fortran.hpp"
#include "physics/jules/gauss_jls.hpp"
#include "physics/jules/modules/jules_snow_mod.hpp"
#include "physics/jules/modules/jules_soil_mod.hpp"
#include "physics/jules/modules/jules_surface_mod.hpp"

namespace lfric::physics {

void ice_htc(int lice_pts, int npnts, int nshyd, double timestep, V1<int> lice_index, V1<double> dz,
             V1<double> surf_ht_flux, V2<double> tsoil) {
  using jules_snow_mod::snow_hcap;
  using jules_snow_mod::snow_hcon;
  using jules_soil_mod::gamma_t;
  constexpr bool use_lims_gauss = true;
  lice_index.lo = 1;
  dz.lo = 1;
  surf_ht_flux.lo = 1;
  tsoil = rebound(tsoil, 1, tsoil.n1, 1);

  if (jules_surface_mod::l_land_ice_imp) {
    A2<double> h_flux(1, npnts, 0, nshyd);
    A2<double> dhflux_dtsl1(1, npnts, 0, nshyd), dhflux_dtsl2(1, npnts, 0, nshyd);
    A2<double> a(1, npnts, 1, nshyd), b(1, npnts, 1, nshyd), c(1, npnts, 1, nshyd), d(1, npnts, 1, nshyd);
    A2<double> dtsoil(1, npnts, 1, nshyd), dtsoilmax(1, npnts, 1, nshyd), dtsoilmin(1, npnts, 1, nshyd);

    for (int n = 1; n <= nshyd - 1; ++n) {
      for (int j = 1; j <= lice_pts; ++j) {
        const int i = lice_index(j);
        h_flux(i, n) = -snow_hcon * 2.0 * (tsoil(i, n + 1) - tsoil(i, n)) / (dz(n + 1) + dz(n));
        dhflux_dtsl1(i, n) = snow_hcon * 2.0 / (dz(n + 1) + dz(n));
        dhflux_dtsl2(i, n) = -snow_hcon * 2.0 / (dz(n + 1) + dz(n));
      }
    }

    for (int j = 1; j <= lice_pts; ++j) {
      const int i = lice_index(j);
      h_flux(i, 0) = surf_ht_flux(i);
      dhflux_dtsl1(i, 0) = 0.0;
      dhflux_dtsl2(i, 0) = 0.0;
      h_flux(i, nshyd) = 0.0;
      dhflux_dtsl1(i, nshyd) = 0.0;
      dhflux_dtsl2(i, nshyd) = 0.0;
    }

    for (int n = 1; n <= nshyd; ++n) {
      for (int j = 1; j <= lice_pts; ++j) {
        const int i = lice_index(j);
        const double gamcon = gamma_t * timestep / (snow_hcap * dz(n));
        a(i, n) = -gamcon * dhflux_dtsl1(i, n - 1);
        b(i, n) = 1.0 - gamcon * (dhflux_dtsl2(i, n - 1) - dhflux_dtsl1(i, n));
        c(i, n) = gamcon * dhflux_dtsl2(i, n);
        d(i, n) = (-h_flux(i, n) + h_flux(i, n - 1)) * timestep / (snow_hcap * dz(n));
      }
    }

    for (int n = 1; n <= nshyd; ++n) {
      for (int l = 1; l <= npnts; ++l) {
        dtsoilmin(l, n) = -1.0e4;
        dtsoilmax(l, n) = 1.0e4;
      }
    }

    gauss(nshyd, npnts, lice_pts, use_lims_gauss, lice_index, a, b, c, d, dtsoilmin, dtsoilmax, dtsoil);

    for (int n = 1; n <= nshyd; ++n) {
      for (int j = 1; j <= lice_pts; ++j) {
        const int i = lice_index(j);
        tsoil(i, n) = tsoil(i, n) + dtsoil(i, n);
      }
    }
  } else {
    A2<double> h_flux(1, npnts, 0, nshyd);
    for (int n = 1; n <= nshyd - 1; ++n) {
      for (int j = 1; j <= lice_pts; ++j) {
        const int i = lice_index(j);
        h_flux(i, n) = -snow_hcon * 2.0 * (tsoil(i, n + 1) - tsoil(i, n)) / (dz(n + 1) + dz(n));
      }
    }

    for (int j = 1; j <= lice_pts; ++j) {
      const int i = lice_index(j);
      h_flux(i, nshyd) = 0.0;
      h_flux(i, 0) = surf_ht_flux(i);
    }

    for (int n = 1; n <= nshyd; ++n) {
      for (int j = 1; j <= lice_pts; ++j) {
        const int i = lice_index(j);
        tsoil(i, n) = tsoil(i, n) + 1.0 / (snow_hcap * dz(n)) * (h_flux(i, n - 1) - h_flux(i, n)) * timestep;
      }
    }
  }
}

}  // namespace lfric::physics
