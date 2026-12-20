// soil_htc (JULES jules/science/soil/soil_htc_jls_mod.f90).
#include "physics/jules/soil_htc_jls.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "physics/fortran.hpp"
#include "physics/jules/gauss_jls.hpp"
#include "physics/jules/heat_con_jls_mod.hpp"
#include "physics/jules/land_state.hpp"
#include "physics/jules/modules/jules_snow_mod.hpp"
#include "physics/jules/modules/jules_soil_biogeochem_mod.hpp"
#include "physics/jules/modules/jules_soil_mod.hpp"
#include "physics/jules/modules/jules_surface_mod.hpp"
#include "physics/jules/modules/jules_surface_types_mod.hpp"
#include "physics/um/modules/conversions_mod.hpp"
#include "physics/um/modules/water_constants_mod.hpp"

namespace lfric::physics {

void soil_htc(int npnts, int nshyd, int nsurft, int soil_pts, double timestep, V1<int> soil_index,
              V1<int> surft_pts, V2<int> surft_index, V2<int> nsnow, V2<double> bexp, V1<double> dz,
              V2<double> tile_frac, V1<double> non_lake_frac, V2<double> hcap, V2<double> hcon,
              V2<double> sathh, V2<double> smcl, V2<double> snowdepth, V1<double> surf_ht_flux,
              V2<double> v_sat, V2<double> w_flux, V2<double> sthf, V2<double> sthu, V2<double> tsoil,
              V2<double> tsoil_deep_gb, int dim_cs1, V3<double> resp_s_soilt) {
  using conversions_mod::zerodegc;
  using jules_soil_mod::facur;
  using jules_soil_mod::gamma_t;
  using jules_soil_mod::mmax;
  using jules_soil_mod::tacur;
  using water_constants_mod::dpsidt;
  using water_constants_mod::hcapi;
  using water_constants_mod::hcapw;
  using water_constants_mod::lf;
  using water_constants_mod::rho_water;
  const double snow_hcon = jules_snow_mod::snow_hcon;
  const bool l_flake_model = jules_surface_mod::l_flake_model;
  const int lake = jules_surface_types_mod::lake;
  (void)dim_cs1;
  (void)resp_s_soilt;
  (void)tsoil_deep_gb;
  if (jules_soil_mod::l_bedrock) throw std::runtime_error("soil_htc: l_bedrock (bedrock) not ported");
  if (jules_soil_biogeochem_mod::l_bgc_heat) throw std::runtime_error("soil_htc: l_bgc_heat not ported");

  constexpr int j_block = 4;
  constexpr bool use_lims_gauss = true;

  // rebind the dummies to the Fortran's declared bounds
  soil_index.lo = 1;
  surft_pts.lo = 1;
  surft_index = rebound(surft_index, 1, surft_index.n1, 1);
  nsnow = rebound(nsnow, 1, nsnow.n1, 1);
  bexp = rebound(bexp, 1, bexp.n1, 1);
  dz.lo = 1;
  tile_frac = rebound(tile_frac, 1, tile_frac.n1, 1);
  non_lake_frac.lo = 1;
  hcap = rebound(hcap, 1, hcap.n1, 1);
  hcon = rebound(hcon, 1, hcon.n1, 0);
  sathh = rebound(sathh, 1, sathh.n1, 1);
  smcl = rebound(smcl, 1, smcl.n1, 1);
  snowdepth = rebound(snowdepth, 1, snowdepth.n1, 1);
  surf_ht_flux.lo = 1;
  v_sat = rebound(v_sat, 1, v_sat.n1, 1);
  w_flux = rebound(w_flux, 1, w_flux.n1, 0);
  sthf = rebound(sthf, 1, sthf.n1, 1);
  sthu = rebound(sthu, 1, sthu.n1, 1);
  tsoil = rebound(tsoil, 1, tsoil.n1, 1);

  const double tiny_0 = std::numeric_limits<double>::min();
  const double small_value = std::numeric_limits<double>::epsilon();

  A1<int> iter_index(1, npnts);
  A1<double> ceacur(1, npnts);
  A2<double> dhsl0(1, npnts, 1, nshyd), dhsl(1, npnts, 1, nshyd), dsmclf(1, npnts, 1, nshyd),
      dthu(1, npnts, 1, nshyd), dtsl(1, npnts, 1, nshyd), dtslmax(1, npnts, 1, nshyd),
      dtslmin(1, npnts, 1, nshyd), hcapt(1, npnts, 1, nshyd), hc(1, npnts, 1, nshyd);
  A1<double> hcons(1, npnts);
  A2<double> h_flux(1, npnts, 0, nshyd), hadv(1, npnts, 1, nshyd), smclf(1, npnts, 1, nshyd),
      smclf0(1, npnts, 1, nshyd), smclsat(1, npnts, 1, nshyd), smclu(1, npnts, 1, nshyd),
      smclu0(1, npnts, 1, nshyd);
  A1<double> smcfu(1, npnts), smcff(1, npnts);
  A2<double> tmax(1, npnts, 1, nshyd), tsl(1, npnts, 0, nshyd), tsl0(1, npnts, 0, nshyd);
  A1<double> v_satk(1, npnts);
  A2<double> work1(1, npnts, 1, nshyd);
  A1<double> hflux_base(1, npnts);
  A1<double> sifact(1, npnts);
  A2<double> dhflux_dtsl1(1, npnts, 0, nshyd), dhflux_dtsl2(1, npnts, 0, nshyd), dhadv_dtsl0(1, npnts, 1, nshyd),
      dhadv_dtsl1(1, npnts, 1, nshyd), dhadv_dtsl2(1, npnts, 1, nshyd), a(1, npnts, 1, nshyd),
      b(1, npnts, 1, nshyd), c(1, npnts, 1, nshyd), d(1, npnts, 1, nshyd);
  B1 iter(npnts, false);

  for (int j = 1; j <= soil_pts; ++j) {
    const int i = soil_index(j);
    tsl(i, 0) = tsoil(i, 1) - zerodegc;
  }

  for (int n = 1; n <= nshyd; ++n) {
    for (int j = 1; j <= soil_pts; ++j) {
      const int i = soil_index(j);
      tsl(i, n) = tsoil(i, n) - zerodegc;
    }
  }

  for (int n = 1; n <= nshyd; ++n) {
    for (int j = 1; j <= soil_pts; ++j) {
      const int i = soil_index(j);
      smclsat(i, n) = rho_water * dz(n) * v_sat(i, n);
      smclf(i, n) = smclsat(i, n) * sthf(i, n);
      smclu(i, n) = smcl(i, n) - smclf(i, n);
    }
  }

  for (int i = 1; i <= npnts; ++i) iter(i) = false;

  for (int j = 1; j <= soil_pts; ++j) {
    const int i = soil_index(j);
    iter(i) = true;
  }

  for (int i = 1; i <= npnts; ++i) v_satk(i) = 0.0;

  for (int n = 1; n <= nshyd - 1; ++n) {
    for (int j = 1; j <= soil_pts; ++j) {
      const int i = soil_index(j);
      smcfu(i) = (dz(n + 1) * sthu(i, n) + dz(n) * sthu(i, n + 1)) / (dz(n + 1) + dz(n));
      smcff(i) = (dz(n + 1) * sthf(i, n) + dz(n) * sthf(i, n + 1)) / (dz(n + 1) + dz(n));
      v_satk(i) = v_sat(i, n);
    }

    heat_con(npnts, V1<double>{&hcon(1, n), 1, npnts}, smcfu, smcff, v_satk, hcons);

    for (int j = 1; j <= soil_pts; ++j) {
      const int i = soil_index(j);
      hc(i, n) = hcons(i);
    }
  }

  for (int i = 1; i <= npnts; ++i) sifact(i) = 0.0;

  for (int n = 1; n <= nsurft; ++n) {
    for (int j = 1; j <= surft_pts(n); ++j) {
      const int i = surft_index(j, n);
      double si_surft = 1.0;

      if (v_sat(i, 1) > std::numeric_limits<double>::epsilon() && nsnow(i, n) == 0) {
        if (snowdepth(i, n) <= 0.5 * dz(1)) {
          si_surft = 1.0 / (1.0 + 2.0 * snowdepth(i, n) / (dz(1) + dz(2)));
        } else {
          si_surft = (dz(1) + dz(2)) / (hc(i, 1) * (2.0 * snowdepth(i, n) - dz(1)) / snow_hcon + 2.0 * dz(1) + dz(2));
        }
      }

      if (!(l_flake_model && n == lake)) {
        sifact(i) = sifact(i) + tile_frac(i, n) * si_surft;
      }
    }
  }

  if (l_flake_model) {
    for (int i = 1; i <= npnts; ++i) {
      if (non_lake_frac(i) > std::numeric_limits<double>::epsilon()) {
        sifact(i) = sifact(i) / non_lake_frac(i);
      }
    }
  }

  // l_bedrock = .false.
  for (int i = 1; i <= npnts; ++i) hflux_base(i) = 0.0;

  for (int j = 1; j <= soil_pts; ++j) {
    for (int n = 1; n <= nshyd - 1; ++n) {
      const int i = soil_index(j);
      h_flux(i, n) = -hc(i, n) * 2.0 * (tsl(i, n + 1) - tsl(i, n)) / (dz(n + 1) + dz(n));
      dhflux_dtsl1(i, n) = hc(i, n) * 2.0 / (dz(n + 1) + dz(n));
      dhflux_dtsl2(i, n) = -hc(i, n) * 2.0 / (dz(n + 1) + dz(n));
    }
  }

  for (int j = 1; j <= soil_pts; ++j) {
    const int i = soil_index(j);
    h_flux(i, nshyd) = hflux_base(i);
    h_flux(i, 0) = surf_ht_flux(i);
    h_flux(i, 1) = sifact(i) * h_flux(i, 1);
    dhflux_dtsl1(i, nshyd) = 0.0;
    dhflux_dtsl2(i, nshyd) = 0.0;
    dhflux_dtsl1(i, 0) = 0.0;
    dhflux_dtsl2(i, 0) = 0.0;
    dhflux_dtsl1(i, 1) = sifact(i) * dhflux_dtsl1(i, 1);
    dhflux_dtsl2(i, 1) = sifact(i) * dhflux_dtsl2(i, 1);
  }

  for (int j = 1; j <= soil_pts; ++j) {
    for (int n = 2; n <= nshyd - 1; ++n) {
      const int i = soil_index(j);
      hadv(i, n) = hcapw * dz(n) *
                   (w_flux(i, n - 1) * (tsl(i, n - 1) - tsl(i, n)) / (dz(n) + dz(n - 1)) +
                    w_flux(i, n) * (tsl(i, n) - tsl(i, n + 1)) / (dz(n) + dz(n + 1)));
      dhadv_dtsl0(i, n) = hcapw * dz(n) * w_flux(i, n - 1) / (dz(n) + dz(n - 1));
      dhadv_dtsl1(i, n) = hcapw * dz(n) *
                          (-w_flux(i, n - 1) / (dz(n) + dz(n - 1)) + w_flux(i, n) / (dz(n) + dz(n + 1)));
      dhadv_dtsl2(i, n) = -hcapw * dz(n) * w_flux(i, n) / (dz(n) + dz(n + 1));
    }
  }

  for (int j = 1; j <= soil_pts; ++j) {
    const int i = soil_index(j);
    hadv(i, 1) = hcapw * dz(1) *
                 (w_flux(i, 0) * (tsl(i, 0) - tsl(i, 1)) / dz(1) +
                  w_flux(i, 1) * (tsl(i, 1) - tsl(i, 2)) / (dz(1) + dz(2)));
    dhadv_dtsl0(i, 1) = 0.0;
    dhadv_dtsl1(i, 1) = hcapw * dz(1) * (-w_flux(i, 0) / dz(1) + w_flux(i, 1) / (dz(1) + dz(2)));
    dhadv_dtsl2(i, 1) = -hcapw * dz(1) * w_flux(i, 1) / (dz(1) + dz(2));
    hadv(i, nshyd) = hcapw * dz(nshyd) * w_flux(i, nshyd - 1) * (tsl(i, nshyd - 1) - tsl(i, nshyd)) /
                     (dz(nshyd) + dz(nshyd - 1));
    dhadv_dtsl0(i, nshyd) = hcapw * dz(nshyd) * w_flux(i, nshyd - 1) / (dz(nshyd) + dz(nshyd - 1));
    dhadv_dtsl1(i, nshyd) = -hcapw * dz(nshyd) * w_flux(i, nshyd - 1) / (dz(nshyd) + dz(nshyd - 1));
    dhadv_dtsl2(i, nshyd) = 0.0;
  }

  for (int j = 1; j <= soil_pts; ++j) {
    for (int n = 1; n <= nshyd; ++n) {
      const int i = soil_index(j);
      if ((v_sat(i, n) > tiny_0) && (smcl(i, n) > small_value)) {
        work1(i, n) = frpow(smcl(i, n) / smclsat(i, n), bexp(i, n));
        if (work1(i, n) > small_value) {
          tmax(i, n) = -sathh(i, n) / (dpsidt * work1(i, n));
          tmax(i, n) = fmax2(tmax(i, n), -zerodegc);
        } else {
          tmax(i, n) = -zerodegc;
        }
      } else {
        tmax(i, n) = -zerodegc;
      }

      dhsl0(i, n) = timestep * (h_flux(i, n - 1) - h_flux(i, n) + hadv(i, n));
      dhsl(i, n) = dhsl0(i, n);
    }
  }

  // l_bgc_heat = .false.

  for (int m = 1; m <= mmax; ++m) {
    int iter_pts = 0;

    for (int j = 1; j <= soil_pts; ++j) {
      const int i = soil_index(j);

      if (iter(i)) {
        iter_pts = iter_pts + 1;
        iter_index(iter_pts) = i;
      }
      iter(i) = false;
    }

    if (iter_pts == 0) break;

    for (int j = 1; j <= iter_pts; ++j) {
      for (int n = 1; n <= nshyd; ++n) {
        const int i = iter_index(j);

        tsl0(i, n) = tsl(i, n);
        smclf0(i, n) = smclf(i, n);
        smclu0(i, n) = smclu(i, n);

        dtslmax(i, n) = 1.0e4 - tsl(i, n);
        dtslmin(i, n) = -zerodegc - tsl(i, n);

        if (tsl(i, n) > tmax(i, n)) {  // All water unfrozen
          dthu(i, n) = 0.0;
          dtslmin(i, n) = tmax(i, n) - tsl(i, n);
        } else if (tsl(i, n) == tmax(i, n) && dhsl(i, n) >= 0.0) {
          dthu(i, n) = 0.0;
        } else {  // Phase changes
          dthu(i, n) = dpsidt * smclsat(i, n) / (bexp(i, n) * sathh(i, n) * rho_water * dz(n)) *
                       frpow(-dpsidt * tsl(i, n) / sathh(i, n), -1.0 / bexp(i, n) - 1.0);
          dtslmax(i, n) = tmax(i, n) - tsl(i, n);
        }

        hcapt(i, n) = hcap(i, n) + (hcapw - hcapi) * smclu(i, n) / dz(n) + hcapi * smcl(i, n) / dz(n) +
                      rho_water * dthu(i, n) * ((hcapw - hcapi) * tsl(i, n) + lf);

        const double gamcon = gamma_t * timestep / (hcapt(i, n) * dz(n));
        a(i, n) = -gamcon * (dhflux_dtsl1(i, n - 1) + dhadv_dtsl0(i, n));
        b(i, n) = 1.0 - gamcon * (dhflux_dtsl2(i, n - 1) - dhflux_dtsl1(i, n) + dhadv_dtsl1(i, n));
        c(i, n) = gamcon * (dhflux_dtsl2(i, n) + dhadv_dtsl2(i, n));
        d(i, n) = 1.0 / (hcapt(i, n) * dz(n)) * dhsl(i, n);
      }
    }

    gauss(nshyd, npnts, iter_pts, use_lims_gauss, iter_index, a, b, c, d, dtslmin, dtslmax, dtsl);

    for (int j = 1; j <= iter_pts; ++j) {
      for (int n = 2; n <= nshyd - 1; ++n) {
        const int i = iter_index(j);
        dhsl(i, n) = dhsl(i, n) - dz(n) * hcapt(i, n) *
                                      (a(i, n) * dtsl(i, n - 1) + (b(i, n) - 1.0) * dtsl(i, n) +
                                       c(i, n) * dtsl(i, n + 1));
      }
    }

    for (int j = 1; j <= iter_pts; ++j) {
      const int i = iter_index(j);
      dhsl(i, 1) = dhsl(i, 1) - dz(1) * hcapt(i, 1) * ((b(i, 1) - 1.0) * dtsl(i, 1) + c(i, 1) * dtsl(i, 2));
      dhsl(i, nshyd) = dhsl(i, nshyd) - dz(nshyd) * hcapt(i, nshyd) *
                                            (a(i, nshyd) * dtsl(i, nshyd - 1) + (b(i, nshyd) - 1.0) * dtsl(i, nshyd));
    }

    for (int j = 1; j <= iter_pts; ++j) {
      for (int n = 1; n <= nshyd; ++n) {
        const int i = iter_index(j);

        tsl(i, n) = tsl(i, n) + dtsl(i, n);

        if (std::abs(dtsl(i, n)) < tacur && tsl(i, n) <= tmax(i, n)) {
          dsmclf(i, n) = -dhsl(i, n) / ((hcapw - hcapi) * tsl(i, n) + lf);
          dsmclf(i, n) = fmax2(dsmclf(i, n), -smclf(i, n));
          dsmclf(i, n) = fmin2(dsmclf(i, n), smclu(i, n));
          smclu(i, n) = smclu(i, n) - dsmclf(i, n);
          smclf(i, n) = smclf(i, n) + dsmclf(i, n);
        }

        if (tsl(i, n) >= tmax(i, n)) {
          smclu(i, n) = smcl(i, n);
          smclf(i, n) = 0.0;
        } else {
          smclu(i, n) = smclsat(i, n) * frpow(-dpsidt * tsl(i, n) / sathh(i, n), -1.0 / bexp(i, n));
          smclf(i, n) = smcl(i, n) - smclu(i, n);
        }

        dsmclf(i, n) = smclf(i, n) - smclf0(i, n);
        dhsl(i, n) = dhsl(i, n) -
                     (hcap(i, n) * dz(n) + hcapw * smclu0(i, n) + hcapi * smclf0(i, n)) * dtsl(i, n) -
                     dsmclf(i, n) * ((hcapi - hcapw) * tsl0(i, n) - lf);

        ceacur(i) = std::abs(dhsl(i, n)) / timestep;

        if (ceacur(i) > facur) {
          iter(i) = true;
        }
      }
    }
  }

  for (int jj = 1; jj <= soil_pts; jj += j_block) {
    for (int n = 1; n <= nshyd; ++n) {
      for (int j = jj; j <= std::min(jj + j_block - 1, soil_pts); ++j) {
        const int i = soil_index(j);
        tsoil(i, n) = tsl(i, n) + zerodegc;
        sthu(i, n) = smclu(i, n) / smclsat(i, n);
        sthf(i, n) = smclf(i, n) / smclsat(i, n);
      }
    }
  }
}

}  // namespace lfric::physics
