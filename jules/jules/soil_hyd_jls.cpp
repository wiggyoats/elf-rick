// soil_hyd (JULES jules/science/soil/soil_hyd_jls_mod.f90).
#include "physics/jules/soil_hyd_jls.hpp"

#include "physics/fortran.hpp"
#include "physics/jules/darcy_ch_jls.hpp"
#include "physics/jules/gauss_jls.hpp"
#include "physics/jules/hyd_con_ch_jls.hpp"
#include "physics/jules/modules/jules_hydrology_mod.hpp"
#include "physics/jules/modules/jules_soil_mod.hpp"
#include "physics/um/modules/water_constants_mod.hpp"

namespace lfric::physics {

namespace {
// x(:,k) of a (npnts,*) array as the (npnts) dummy of the callee
template <class T>
V1<T> col(V2<T> a, int k) {
  return {a.p + std::size_t(k - a.lo2) * a.n1, 1, a.n1};
}
// x(:,k1:k2) as the (npnts,2) dummy of the callee
template <class T>
V2<T> cols(V2<T> a, int k1) {
  return {a.p + std::size_t(k1 - a.lo2) * a.n1, 1, a.n1, 1, 2};
}
}  // namespace

void soil_hyd(int npnts, int nshyd, int soil_pts, double timestep, bool l_top, bool l_soil_sat_down,
              V1<int> soil_index, V2<double> bexp, V1<double> dz, V2<double> ext, V1<double> fw, V2<double> ksz,
              V2<double> sathh, V1<double> sthzw, V2<double> v_sat, V2<double> qbase_l, V1<double> zdepth,
              V2<double> smcl, V2<double> sthu, V2<double> smclsat, V2<double> w_flux, V1<double> smclzw,
              V1<double> smclsatzw) {
  using jules_soil_mod::gamma_w;
  using jules_soil_mod::l_holdwater;
  using water_constants_mod::rho_water;
  const double zw_max = jules_hydrology_mod::zw_max;

  double gamcon, dw, dwzw;
  A2<double> a(1, npnts, 1, nshyd), b(1, npnts, 1, nshyd), c(1, npnts, 1, nshyd), d(1, npnts, 1, nshyd);
  A2<double> dsmcl(1, npnts, 1, nshyd), dsthu(1, npnts, 1, nshyd), dsthumin(1, npnts, 1, nshyd),
      dsthumax(1, npnts, 1, nshyd), dwflux_dsthu1(1, npnts, 1, nshyd), dwflux_dsthu2(1, npnts, 1, nshyd),
      smclu(1, npnts, 1, nshyd);

  // Soil water movement limits: use_lims is true unless l_holdwater
  bool use_lims;
  if (l_holdwater) {
    use_lims = false;
  } else {
    use_lims = true;
  }

  for (int n = 1; n <= nshyd; ++n) {
    for (int j = 1; j <= soil_pts; ++j) {
      const int i = soil_index(j);
      smclsat(i, n) = rho_water * dz(n) * v_sat(i, n);
      smclu(i, n) = sthu(i, n) * smclsat(i, n);
      dsthumin(i, n) = -sthu(i, n);
      dsthumax(i, n) = 1.0 - smcl(i, n) / smclsat(i, n);
      dwflux_dsthu1(i, n) = 0.0;
      dwflux_dsthu2(i, n) = 0.0;
    }
  }

  for (int j = 1; j <= soil_pts; ++j) {
    const int i = soil_index(j);
    w_flux(i, 0) = fw(i);
    smclsatzw(i) = rho_water * v_sat(i, nshyd) * (zw_max - zdepth(nshyd));
    smclzw(i) = sthzw(i) * smclsatzw(i);
  }

  V2<double> dw1 = dwflux_dsthu1.view(), dw2 = dwflux_dsthu2.view();

  // Calculate the lowest layer flux and its derivative.
  hyd_con_ic(npnts, soil_pts, soil_index, col(bexp, nshyd), col(ksz, nshyd), col(sthu, nshyd), col(w_flux, nshyd),
             col(dw1, nshyd));

  // Calculate the fluxes between layers and their derivatives.
  for (int n = 2; n <= nshyd; ++n) {
    darcy_ic(npnts, soil_pts, dz(n - 1), dz(n), soil_index, cols(bexp, n - 1), col(ksz, n - 1),
             cols(sathh, n - 1), col(sthu, n - 1), col(sthu, n), col(w_flux, n - 1), col(dw1, n - 1),
             col(dw2, n - 1));
  }

  if (l_top) {
    for (int j = 1; j <= soil_pts; ++j) {
      const int i = soil_index(j);
      dwzw = (smclzw(i) - smclsatzw(i)) / timestep + (w_flux(i, nshyd) - qbase_l(i, nshyd + 1));
      if (dwzw > 0.0) {
        w_flux(i, nshyd) = w_flux(i, nshyd) - dwzw;
      }
    }
  }

  if (l_soil_sat_down) {
    for (int n = 1; n <= nshyd; ++n) {
      for (int j = 1; j <= soil_pts; ++j) {
        const int i = soil_index(j);
        dsmcl(i, n) = (w_flux(i, n - 1) - w_flux(i, n) - ext(i, n)) * timestep;
        if (l_top) dsmcl(i, n) = dsmcl(i, n) - qbase_l(i, n) * timestep;

        if (dsmcl(i, n) > (smclsat(i, n) - smcl(i, n))) {
          dsmcl(i, n) = smclsat(i, n) - smcl(i, n);
          w_flux(i, n) = w_flux(i, n - 1) - dsmcl(i, n) / timestep - ext(i, n);
          if (l_top) w_flux(i, n) = w_flux(i, n) - qbase_l(i, n);
        }
        if (l_top) {
          if (smcl(i, n) + dsmcl(i, n) < 0.0) {
            dsmcl(i, n) = -smcl(i, n);
            w_flux(i, n) = w_flux(i, n - 1) - ext(i, n) - qbase_l(i, n) - dsmcl(i, n) / timestep;
          }
        }
      }
    }
  } else {
    for (int n = nshyd; n >= 1; --n) {
      for (int j = 1; j <= soil_pts; ++j) {
        const int i = soil_index(j);
        dsmcl(i, n) = (w_flux(i, n - 1) - w_flux(i, n) - ext(i, n)) * timestep;
        if (l_top) dsmcl(i, n) = dsmcl(i, n) - qbase_l(i, n) * timestep;

        if (dsmcl(i, n) > (smclsat(i, n) - smcl(i, n))) {
          dsmcl(i, n) = smclsat(i, n) - smcl(i, n);
          w_flux(i, n - 1) = dsmcl(i, n) / timestep + w_flux(i, n) + ext(i, n);
          if (l_top) w_flux(i, n - 1) = w_flux(i, n - 1) + qbase_l(i, n);
        }
        if (l_top) {
          if (smcl(i, n) + dsmcl(i, n) < 0.0 && n > 1) {
            dsmcl(i, n) = -smcl(i, n);
            w_flux(i, n - 1) = w_flux(i, n) + ext(i, n) + qbase_l(i, n) + dsmcl(i, n) / timestep;
          }
        }
      }
    }
  }

  // Calculate the tridiagonal coefficients
  for (int j = 1; j <= soil_pts; ++j) {
    const int i = soil_index(j);
    gamcon = gamma_w * timestep / smclsat(i, 1);
    a(i, 1) = 0.0;
    b(i, 1) = 1.0 + gamcon * dwflux_dsthu1(i, 1);
    c(i, 1) = gamcon * dwflux_dsthu2(i, 1);
    d(i, 1) = dsmcl(i, 1) / smclsat(i, 1);
  }

  for (int n = 2; n <= nshyd; ++n) {
    for (int j = 1; j <= soil_pts; ++j) {
      const int i = soil_index(j);
      gamcon = gamma_w * timestep / smclsat(i, n);
      a(i, n) = -gamcon * dwflux_dsthu1(i, n - 1);
      b(i, n) = 1.0 - gamcon * (dwflux_dsthu2(i, n - 1) - dwflux_dsthu1(i, n));
      c(i, n) = gamcon * dwflux_dsthu2(i, n);
      d(i, n) = dsmcl(i, n) / smclsat(i, n);
    }
  }

  // Solve the tridiagonal system for the increments in unfrozen soil wetness
  gauss(nshyd, npnts, soil_pts, use_lims, soil_index, a, b, c, d, dsthumin, dsthumax, dsthu);

  if (!l_holdwater) {
    for (int n = 1; n <= nshyd; ++n) {
      for (int j = 1; j <= soil_pts; ++j) {
        const int i = soil_index(j);
        dsmcl(i, n) = dsthu(i, n) * smclsat(i, n);
        w_flux(i, n) = w_flux(i, n - 1) - ext(i, n) - dsmcl(i, n) / timestep;
        if (l_top) w_flux(i, n) = w_flux(i, n) - qbase_l(i, n);
      }
    }
  } else {  // l_holdwater
    if (l_soil_sat_down) {
      for (int n = 1; n <= nshyd; ++n) {
        for (int j = 1; j <= soil_pts; ++j) {
          const int i = soil_index(j);
          dsmcl(i, n) = dsthu(i, n) * smclsat(i, n);
          if (dsmcl(i, n) > (smclsat(i, n) - smcl(i, n))) {
            if (n < nshyd) {
              dsthu(i, n + 1) = dsthu(i, n + 1) + (dsmcl(i, n) - (smclsat(i, n) - smcl(i, n))) / smclsat(i, n + 1);
            }
            dsmcl(i, n) = smclsat(i, n) - smcl(i, n);
          }
          if (smcl(i, n) + dsmcl(i, n) < 0.0) {
            if (n < nshyd) {
              dsthu(i, n + 1) = dsthu(i, n + 1) + (dsmcl(i, n) + smcl(i, n)) / smclsat(i, n + 1);
            }
            dsmcl(i, n) = -smcl(i, n);
          }
          w_flux(i, n) = w_flux(i, n - 1) - ext(i, n) - (dsmcl(i, n) / timestep);
          if (l_top) {
            w_flux(i, n) = w_flux(i, n) - qbase_l(i, n);
          }
        }
      }
    } else {  // l_soil_sat_down = FALSE
      for (int n = nshyd; n >= 1; --n) {
        for (int j = 1; j <= soil_pts; ++j) {
          const int i = soil_index(j);
          dsmcl(i, n) = dsthu(i, n) * smclsat(i, n);
          if (dsmcl(i, n) > (smclsat(i, n) - smcl(i, n))) {
            if (n > 1) {
              dsthu(i, n - 1) = dsthu(i, n - 1) + (dsmcl(i, n) - (smclsat(i, n) - smcl(i, n))) / smclsat(i, n - 1);
            }
            dsmcl(i, n) = smclsat(i, n) - smcl(i, n);
          }
          if (smcl(i, n) + dsmcl(i, n) < 0.0) {
            if (n > 1) {
              dsthu(i, n - 1) = dsthu(i, n - 1) + (dsmcl(i, n) + smcl(i, n)) / smclsat(i, n - 1);
            }
            dsmcl(i, n) = -smcl(i, n);
          }
          w_flux(i, n - 1) = w_flux(i, n) + ext(i, n) + (dsmcl(i, n) / timestep);
          if (l_top) {
            w_flux(i, n - 1) = w_flux(i, n - 1) + qbase_l(i, n);
          }
        }
      }
    }
  }

  if (l_top) {
    for (int j = 1; j <= soil_pts; ++j) {
      const int i = soil_index(j);
      if (smcl(i, nshyd) + dsmcl(i, nshyd) < 0.0) {
        dsmcl(i, nshyd) = -smcl(i, nshyd);
        w_flux(i, nshyd) = w_flux(i, nshyd - 1) - ext(i, nshyd) - qbase_l(i, nshyd) - dsmcl(i, nshyd) / timestep;
      }

      dwzw = (smclzw(i) - smclsatzw(i)) / timestep + (w_flux(i, nshyd) - qbase_l(i, nshyd + 1));
      if (dwzw > 0.0) {
        w_flux(i, nshyd) = w_flux(i, nshyd) - dwzw;
        dsmcl(i, nshyd) = dsmcl(i, nshyd) + dwzw * timestep;
      }
    }

    for (int n = nshyd; n >= 1; --n) {
      for (int j = 1; j <= soil_pts; ++j) {
        const int i = soil_index(j);
        dw = (smcl(i, n) + dsmcl(i, n) - smclsat(i, n)) / timestep;
        if (dw >= 0.0) {
          dsmcl(i, n) = smclsat(i, n) - smcl(i, n);
          w_flux(i, n - 1) = w_flux(i, n - 1) - dw;
          if (n != 1) dsmcl(i, n - 1) = dsmcl(i, n - 1) + dw * timestep;
        }
      }
    }
  }

  // Update the prognostic variables.
  for (int n = 1; n <= nshyd; ++n) {
    for (int j = 1; j <= soil_pts; ++j) {
      const int i = soil_index(j);
      smclu(i, n) = smclu(i, n) + dsmcl(i, n);
      smcl(i, n) = smcl(i, n) + dsmcl(i, n);
      sthu(i, n) = smclu(i, n) / smclsat(i, n);
    }
  }
}

}  // namespace lfric::physics
