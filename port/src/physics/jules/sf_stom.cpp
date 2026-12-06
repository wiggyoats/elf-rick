// sf_stom (JULES jules/science/surface/sf_stom_jls_mod.f90).
#include "physics/jules/sf_stom.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

#include "physics/fortran.hpp"
#include "physics/jules/cn_utils.hpp"
#include "physics/jules/leaf.hpp"
#include "physics/jules/leaf_limits.hpp"
#include "physics/jules/modules/c_rmol_mod.hpp"
#include "physics/jules/modules/ccarbon_mod.hpp"
#include "physics/jules/modules/jules_surface_mod.hpp"
#include "physics/jules/modules/jules_surface_types_mod.hpp"
#include "physics/jules/modules/jules_vegetation_mod.hpp"
#include "physics/jules/modules/pftparm_mod.hpp"
#include "physics/um/modules/conversions_mod.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics {

namespace {

// calc_photo_parameters (Collatz branch): vcmax and the dark respiration rate.
void calc_photo_parameters(int ft, int pft_photo_model, int veg_pts, V1<int> veg_index, V1<double> denom,
                           V1<double> nleaf, V1<double> qtenf_term, V1<double> rd_dark, V1<double> vcmax,
                           int land_pts) {
  using namespace jules_vegetation_mod;
  if (pft_photo_model != photo_collatz) throw std::runtime_error("sf_stom: photo_farquhar not ported");
  if (l_trait_phys) throw std::runtime_error("sf_stom: l_trait_phys not ported");
  A1<double> vcmax_ref(1, land_pts);  // REAL :: vcmax_ref(land_pts)

  // photo_jv_model /= jv_ntotal here (imdi): recip_j and recip_v are not set
  for (int m = 1; m <= veg_pts; ++m) {
    const int l = veg_index(m);
    vcmax_ref(l) = pftparm::neff[ft - 1] * nleaf(l);
  }
  // photo_collatz
  for (int m = 1; m <= veg_pts; ++m) {
    const int l = veg_index(m);
    vcmax(l) = (vcmax_ref(l) * qtenf_term(l)) / denom(l);
  }
  // Dark respiration
  for (int m = 1; m <= veg_pts; ++m) {
    const int l = veg_index(m);
    rd_dark(l) = pftparm::fd[ft - 1] * vcmax(l);
  }
}

}  // namespace

void sf_stom(int land_pts, V1<int> land_index, int veg_pts, V1<int> veg_index, int ft, double co2,
             bool l_co2_interactive, V1<double> fsmc, V1<double> ht, V1<double> ipar, V1<double> lai,
             V1<double> /*canht*/, V1<double> pstar, V1<double> q1, V1<double> ra, V1<double> tstar,
             V1<double> /*o3*/, int can_rad_mod, int ilayers, V1<double> /*psi_root_zone*/, V1<double> /*lwp_c*/,
             V1<double> gpp, V1<double> npp, V1<double> resp_p, V1<double> resp_l, V1<double> resp_r,
             V1<double> resp_w, V1<double> /*growth_sug*/, V1<double> /*f_nsc*/, V1<double> n_leaf,
             V1<double> n_root, V1<double> n_stem, V1<double> lai_bal, V1<double> gc, V2<double> fapar_sun,
             V2<double> fapar_shd, V2<double> fsun, V1<double> flux_o3, V1<double> fo3, V1<double> fapar_diag,
             V1<double> apar_diag, V1<double> isoprene, V1<double> terpene, V1<double> methanol,
             V1<double> acetone, V1<int> open_index, int& open_pts) {
  using namespace jules_vegetation_mod;
  using c_rmol::rmol;
  using jules_surface_mod::cmass;
  using jules_surface_mod::iter;
  using jules_surface_mod::o2;
  namespace pp = pftparm;

  constexpr double cconu = 12.0e-3;
  constexpr double conpar = 2.19e5;
  constexpr double t_ref = conversions_mod::zerodegc + 25.0;
  constexpr double eps = std::numeric_limits<double>::epsilon();  // EPSILON(0.0)
  const int i = ft - 1;                                            // 0-based pftparm index

  // ---- options that are not ported ----
  if (l_co2_interactive) throw std::runtime_error("sf_stom: l_co2_interactive not ported");
  if (can_rad_mod != 5 && can_rad_mod != 6) throw std::runtime_error("sf_stom: can_rad_mod 1 and 4 not ported");
  if (stomata_model != stomata_jacobs) throw std::runtime_error("sf_stom: stomata_model not ported");
  if (l_o3_damage) throw std::runtime_error("sf_stom: l_o3_damage not ported");
  if (l_trait_phys) throw std::runtime_error("sf_stom: l_trait_phys not ported");
  if (l_sugar) throw std::runtime_error("sf_stom: l_sugar not ported");
  if (l_red) throw std::runtime_error("sf_stom: l_red not ported");
  if (l_bvoc_emis) throw std::runtime_error("sf_stom: l_bvoc_emis not ported");
  if (l_crop) throw std::runtime_error("sf_stom: l_crop not ported");

  // ---- work arrays (uninitialised = signalling NaN, as in the reference build) ----
  auto D = [&]() { return A1<double>(1, land_pts); };
  A1<double> anetc = D(), co2c = D(), ci = D(), dq = D(), dqc = D(), i2_shd = D(), i2_sun = D(),
             nleaf_top = D(), qs = D(), ra_rc = D(), rdc = D(), rdmean = D(), nlmean = D(), resp_p_g = D(),
             resp_p_m = D(), root = D(), fsmc_scale = D(), denom = D(), ccp = D(), icr = D(), je = D(),
             je_shd = D(), je_sun = D(), jmax = D(), kc = D(), km = D(), ko = D(), jmax_temp = D(),
             qtenf_term = D(), vcmax_temp = D(), vcmax = D(), anetl = D(), anetl_sun = D(), anetl_shd = D(),
             apar = D(), acr = D(), ca = D(), gl = D(), gl_sun = D(), gl_shd = D(), oa = D(), rd = D(),
             rd_dark = D(), rd_sun = D(), rd_shd = D(), wcarb = D(), wexpt = D(), wlite = D(), wlitev_sun = D(),
             wlitev_shd = D(), dlai = D(), nleaf_layer = D(), can_averaging_fac = D(), o3mol = D(),
             flux_o3_l_sun = D(), flux_o3_l_shd = D(), fo3_l_sun = D(), fo3_l_shd = D(), jv25 = D();
  A1<int> clos_index(1, land_pts);
  int clos_pts = 0;

  for (int l = 1; l <= land_pts; ++l) {
    flux_o3(l) = 0.0;
    fo3(l) = 1.0;  // l_o3_damage is .FALSE.
    isoprene(l) = 0.0;
    terpene(l) = 0.0;
    methanol(l) = 0.0;
    acetone(l) = 0.0;
    fsmc_scale(l) = 1.0;
  }

  // can_rad_mod 4, 5, 6: zero the canopy sums
  for (int l = 1; l <= land_pts; ++l) {
    anetc(l) = 0.0;
    gc(l) = 0.0;
    rdc(l) = 0.0;
    rdmean(l) = 0.0;
  }

  // Photosynthesis model of this type
  int pft_photo_model = 0;
  if (photo_model == photo_collatz) {
    pft_photo_model = photo_collatz;
  } else if (photo_model == photo_farquhar) {
    if (pp::c3[i] == 1) throw std::runtime_error("sf_stom: photo_farquhar not ported");
    pft_photo_model = photo_collatz;
  } else if (photo_model == photo_sox_collatz) {
    pft_photo_model = photo_collatz;
  } else {
    throw std::runtime_error("sf_stom: photo_model not ported");
  }

  // C4 plants have no compensation point
  if (pp::c3[i] == 0) {
    for (int l = 1; l <= land_pts; ++l) ccp(l) = 0.0;
  }

  // Saturated specific humidity at the surface
  qsat(&qs(1), &tstar(1), &pstar(1), land_pts);

  const double dq_min = 0.0;  // stomata_jacobs

  // CO2 concentration
  for (int m = 1; m <= veg_pts; ++m) {
    const int l = veg_index(m);
    co2c(l) = co2;
  }

  // Humidity deficit
  for (int m = 1; m <= veg_pts; ++m) {
    const int l = veg_index(m);
    dq(l) = fmax2(dq_min, (qs(l) - q1(l)));
  }

  // Absorbed PAR etc
  for (int m = 1; m <= veg_pts; ++m) {
    const int l = veg_index(m);
    apar(l) = (1.0 - pp::omega[i]) * ipar(l);
    acr(l) = apar(l) / conpar;
    nleaf_top(l) = pp::nl0[i];  // l_trait_phys is .FALSE.
  }

  // can_rad_mod 5, 6
  for (int m = 1; m <= veg_pts; ++m) {
    const int l = veg_index(m);
    icr(l) = ipar(l) / conpar;
  }

  // can_rad_mod 4, 5, 6
  for (int m = 1; m <= veg_pts; ++m) {
    const int l = veg_index(m);
    dlai(l) = lai(l) / double(ilayers);
  }

  // Partial pressures of O2 (C3) and CO2
  if (pp::c3[i] == 1) {
    for (int m = 1; m <= veg_pts; ++m) {
      const int l = veg_index(m);
      oa(l) = o2 / ccarbon::epo2 * pstar(l);
    }
  }
  for (int m = 1; m <= veg_pts; ++m) {
    const int l = veg_index(m);
    ca(l) = co2c(l) / ccarbon::epco2 * pstar(l);
  }

  // photo_collatz: temperature dependence of the rate parameters
  for (int m = 1; m <= veg_pts; ++m) {
    const int l = veg_index(m);
    const double tdegc = tstar(l) - conversions_mod::zerodegc;
    const double power = 0.1 * (tdegc - 25.0);
    denom(l) = (1.0 + std::exp(0.3 * (tdegc - pp::tupp[i]))) * (1.0 + std::exp(0.3 * (pp::tlow[i] - tdegc)));
    qtenf_term(l) = frpow(pp::q10_leaf[i], power);
    if (pp::c3[i] == 1) {
      const double tau = 2600.0 * frpow(0.57, power);
      ccp(l) = 0.5 * oa(l) / tau;
      kc(l) = 30.0 * frpow(2.1, power);
      ko(l) = 30000.0 * frpow(1.2, power);
    }
  }

  // can_rad_mod 5, 6: loop over the canopy layers
  for (int n = 1; n <= ilayers; ++n) {
    for (int m = 1; m <= veg_pts; ++m) {
      const int l = veg_index(m);
      gl(l) = 0.0;
      if (can_rad_mod == 6) {
        nleaf_layer(l) = nleaf_top(l) * std::exp((n - 1) * dlai(l) * (-pp::knl[i]));
      } else {
        nleaf_layer(l) = nleaf_top(l) * std::exp((n - 1) / double(ilayers) * (-pp::kn[i]));
      }
    }

    calc_photo_parameters(ft, pft_photo_model, veg_pts, veg_index, denom, nleaf_layer, qtenf_term, rd_dark, vcmax,
                          land_pts);

    // Iterate the conductance of the sunlit and shaded leaves
    for (int k = 1; k <= iter; ++k) {
      for (int m = 1; m <= veg_pts; ++m) {
        const int l = veg_index(m);
        ra_rc(l) = ra(l) * gl(l);
        dqc(l) = dq(l) / (1.0 + ra_rc(l));
        rd_sun(l) = rd_dark(l);
        rd_shd(l) = rd_dark(l);
      }

      leaf_limits(ft, land_pts, pft_photo_model, veg_pts, veg_index, acr, apar, ca, ccp, dqc, fsmc, je, kc, km, ko,
                  oa, pstar, vcmax, clos_pts, open_pts, clos_index, open_index, ci, wcarb, wexpt, wlite);

      // photo_collatz
      for (int m = 1; m <= open_pts; ++m) {
        const int l = veg_index(open_index(m));
        wlitev_sun(l) = wlite(l) / apar(l) * fapar_sun(l, n) * ipar(l);
        wlitev_shd(l) = wlite(l) / apar(l) * fapar_shd(l, n) * ipar(l);
      }

      // Light inhibition of the dark respiration
      for (int m = 1; m <= open_pts; ++m) {
        const int l = veg_index(open_index(m));
        if (fapar_sun(l, n) * icr(l) * fsun(l, n) * dlai(l) * 1.0e6 > 10.0) rd_sun(l) = 0.7 * rd_sun(l);
        if (fapar_shd(l, n) * icr(l) * (1.0 - fsun(l, n)) * dlai(l) * 1.0e6 > 10.0) rd_shd(l) = 0.7 * rd_shd(l);
      }

      leaf(clos_pts, ft, land_pts, open_pts, pft_photo_model, veg_pts, clos_index, open_index, veg_index, ca, ci,
           fsmc, o3mol, ra, tstar, wcarb, wexpt, wlitev_sun, rd_sun, anetl_sun, flux_o3_l_sun, fo3_l_sun, gl_sun);

      leaf(clos_pts, ft, land_pts, open_pts, pft_photo_model, veg_pts, clos_index, open_index, veg_index, ca, ci,
           fsmc, o3mol, ra, tstar, wcarb, wexpt, wlitev_shd, rd_shd, anetl_shd, flux_o3_l_shd, fo3_l_shd, gl_shd);

      // Sun/shade-weighted conductance and dark respiration
      for (int m = 1; m <= veg_pts; ++m) {
        const int l = veg_index(m);
        gl(l) = fsun(l, n) * gl_sun(l) + (1.0 - fsun(l, n)) * gl_shd(l);
        rd(l) = fsun(l, n) * rd_sun(l) + (1.0 - fsun(l, n)) * rd_shd(l);
      }
    }

    // Accumulate over the canopy
    for (int m = 1; m <= veg_pts; ++m) {
      const int l = veg_index(m);
      anetl(l) = fsun(l, n) * anetl_sun(l) + (1.0 - fsun(l, n)) * anetl_shd(l);
      anetc(l) = anetc(l) + anetl(l) * dlai(l);
      gc(l) = gc(l) + gl(l) * dlai(l);
      rdc(l) = rdc(l) + rd(l) * dlai(l);
      rdmean(l) = rdmean(l) + rd(l) / double(ilayers);
    }
  }

  // Canopy averaging factor for the leaf nitrogen
  get_can_ave_fac(ft, land_pts, veg_pts, veg_index, lai, can_averaging_fac);

  // Respiration and net primary productivity
  for (int m = 1; m <= veg_pts; ++m) {
    const int l = veg_index(m);

    // Balanced LAI (not l_red)
    lai_bal(l) = frpow(pp::a_ws[i] * pp::eta_sl[i] * ht(l) / pp::a_wl[i], 1.0 / (pp::b_wl[i] - 1.0));

    // Nitrogen contents (non-crop, not l_trait_phys)
    n_leaf(l) = nleaf_from_lai(ft, lai(l), can_averaging_fac(l));
    root(l) = pp::sigl[i] * lai_bal(l);
    n_root(l) = pp::nr_nl[i] * pp::nl0[i] * root(l);
    if (l_stem_resp_fix) {
      n_stem(l) = pp::ns_nl[i] * pp::nl0[i] * pp::eta_sl[i] * ht(l) * lai_bal(l);
    } else {
      n_stem(l) = pp::ns_nl[i] * pp::nl0[i] * pp::eta_sl[i] * ht(l) * lai(l);
    }
    nlmean(l) = pp::nl0[i] * can_averaging_fac(l) * pp::sigl[i];

    // Gross primary productivity
    gpp(l) = cconu * (anetc(l) + rdc(l) * fsmc(l));

    if (l_scale_resp_pm) {
      fsmc_scale(l) = fsmc(l);
    }

    // Plant respiration (not l_sugar)
    if (lai(l) > eps) {
      resp_p_m(l) = cconu * rdc(l) * (n_leaf(l) * fsmc(l) + n_stem(l) * fsmc_scale(l) + n_root(l) * fsmc_scale(l)) /
                    n_leaf(l);
      resp_w(l) = cconu * rdc(l) * n_stem(l) * fsmc_scale(l) / n_leaf(l);
      resp_r(l) = cconu * rdc(l) * n_root(l) * fsmc_scale(l) / n_leaf(l);
      resp_l(l) = cconu * rdc(l) * fsmc(l);
    } else {
      resp_w(l) = cconu * rdmean(l) * n_stem(l) * fsmc_scale(l) / nlmean(l);
      resp_r(l) = cconu * rdmean(l) * n_root(l) * fsmc_scale(l) / nlmean(l);
      resp_l(l) = cconu * rdc(l) * fsmc(l);
      resp_p_m(l) = resp_w(l) + resp_r(l) + resp_l(l);
    }

    // Growth respiration and total plant respiration
    resp_p_g(l) = pp::r_grow[i] * (gpp(l) - resp_p_m(l));
    resp_p(l) = resp_p_m(l) + resp_p_g(l);

    // Net primary productivity
    npp(l) = gpp(l) - resp_p(l);
  }

  // Diagnostics of the absorbed PAR
  for (int l = 1; l <= land_pts; ++l) {
    fapar_diag(l) = 0.0;
    apar_diag(l) = 0.0;
  }
  if (l_fapar_diag) {
    for (int m = 1; m <= veg_pts; ++m) {
      const int l = veg_index(m);
      double sum = 0.0;  // SUM(fsun(l,:) * fapar_sun(l,:) + (1.0 - fsun(l,:)) * fapar_shd(l,:))
      for (int q = 1; q <= ilayers; ++q) sum = sum + (fsun(l, q) * fapar_sun(l, q) + (1.0 - fsun(l, q)) * fapar_shd(l, q));
      fapar_diag(l) = sum * dlai(l);
    }
    for (int l = 1; l <= land_pts; ++l) apar_diag(l) = fapar_diag(l) * ipar(l);
  }
  (void)land_index;
  (void)rmol;
  (void)cmass;
  (void)t_ref;
  (void)i2_sun;
  (void)i2_shd;
  (void)je_sun;
  (void)je_shd;
  (void)jmax;
  (void)jmax_temp;
  (void)vcmax_temp;
  (void)jv25;
}

}  // namespace lfric::physics
