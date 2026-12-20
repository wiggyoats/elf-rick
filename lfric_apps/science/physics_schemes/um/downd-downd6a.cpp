// downd-downd6a (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/downd-downd6a.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/fortran.hpp"
#include "support/farray.hpp"
#include "support/f2c_rt.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/cv_param_mod.hpp"
#include "science/physics_schemes/um/modules/wtrac_conv_mod.hpp"
#include "science/physics_schemes/um/ddraught-6a.hpp"
#include "science/physics_schemes/um/chg_phse-chgphs3c.hpp"
#include "science/physics_schemes/um/pevp_bcb-5a.hpp"

namespace lfric::physics {

// downd_6a (downd-downd6a.f90 lines 29-685)
void downd_6a(int npnts, int np_full, int k, int kct, int ntra, int n_wtrac, int nddon_a, int* iccb_p, lg l_tracer, lg* bwater_k_p, double timestep, double* the_k_p, double* the_km1_p, double* qe_k_p, double* qe_km1_p, double* qse_km1_p, double* p_km1_p, double* delpk_p, double* delpkm1_p, double* exk_p, double* exkm1_p, double* deltd_p, double* delqd_p, double* amdetk_p, double* ekm14_p, double* ekm34_p, double* flx_ud_k_p, double* cca_p, double* trae_k_p, double* trae_km1_p, double* deltrad_p, lg* bdd_start_p, lg* bddwt_k_p, lg* bddwt_km1_p, lg* bdd_on_p, double* thdd_k_p, double* qdd_k_p, double* dthbydt_k_p, double* dthbydt_km1_p, double* dqbydt_k_p, double* dqbydt_km1_p, double* rain_p, double* snow_p, double* precip_k_p, double* rain_env_p, double* snow_env_p, double* rain_dd_p, double* snow_dd_p, double* flx_dd_k_p, double* tradd_k_p, double* dtrabydt_k_p, double* dtrabydt_km1_p, void* wtrac_dd_p, void* wtrac_ev_p) {
  using planet_constants_mod::g;
  using cv_param_mod::ddptef;
  using wtrac_conv_mod::l_wtrac_conv;
  V1<int> iccb{iccb_p, 1};
  V1<lg> bwater_k{bwater_k_p, 1};
  V1<double> the_k{the_k_p, 1};
  V1<double> the_km1{the_km1_p, 1};
  V1<double> qe_k{qe_k_p, 1};
  V1<double> qe_km1{qe_km1_p, 1};
  V1<double> qse_km1{qse_km1_p, 1};
  V1<double> p_km1{p_km1_p, 1};
  V1<double> delpk{delpk_p, 1};
  V1<double> delpkm1{delpkm1_p, 1};
  V1<double> exk{exk_p, 1};
  V1<double> exkm1{exkm1_p, 1};
  V1<double> deltd{deltd_p, 1};
  V1<double> delqd{delqd_p, 1};
  V1<double> amdetk{amdetk_p, 1};
  V1<double> ekm14{ekm14_p, 1};
  V1<double> ekm34{ekm34_p, 1};
  V1<double> flx_ud_k{flx_ud_k_p, 1};
  V1<double> cca{cca_p, 1};
  V2<double> trae_k{trae_k_p, 1, (npnts), 1};
  V2<double> trae_km1{trae_km1_p, 1, (npnts), 1};
  V2<double> deltrad{deltrad_p, 1, (npnts), 1};
  V1<lg> bdd_start{bdd_start_p, 1};
  V1<lg> bddwt_k{bddwt_k_p, 1};
  V1<lg> bddwt_km1{bddwt_km1_p, 1};
  V1<lg> bdd_on{bdd_on_p, 1};
  V1<double> thdd_k{thdd_k_p, 1};
  V1<double> qdd_k{qdd_k_p, 1};
  V1<double> dthbydt_k{dthbydt_k_p, 1};
  V1<double> dthbydt_km1{dthbydt_km1_p, 1};
  V1<double> dqbydt_k{dqbydt_k_p, 1};
  V1<double> dqbydt_km1{dqbydt_km1_p, 1};
  V1<double> rain{rain_p, 1};
  V1<double> snow{snow_p, 1};
  V1<double> precip_k{precip_k_p, 1};
  V1<double> rain_env{rain_env_p, 1};
  V1<double> snow_env{snow_env_p, 1};
  V1<double> rain_dd{rain_dd_p, 1};
  V1<double> snow_dd{snow_dd_p, 1};
  V1<double> flx_dd_k{flx_dd_k_p, 1};
  V2<double> tradd_k{tradd_k_p, 1, (npnts), 1};
  V2<double> dtrabydt_k{dtrabydt_k_p, 1, (np_full), 1};
  V2<double> dtrabydt_km1{dtrabydt_km1_p, 1, (np_full), 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "DOWND_6A";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int ktra = uninit_value<int>();
  [[maybe_unused]] int i_wt = uninit_value<int>();
  [[maybe_unused]] int nddon = uninit_value<int>();
  [[maybe_unused]] A1<int> index1(1, nddon_a);
  [[maybe_unused]] A2<lg> bwork(1, nddon_a, 1, 5);
  [[maybe_unused]] A1<lg> b_dd_end(1, npnts);
  [[maybe_unused]] A2<double> work(1, nddon_a, 1, 38);
  [[maybe_unused]] A1<double> qse_km1_c(1, nddon_a);
  [[maybe_unused]] A2<double> tradd_k_c(1, nddon_a, 1, ntra);
  [[maybe_unused]] A2<double> trae_k_c(1, nddon_a, 1, ntra);
  [[maybe_unused]] A2<double> trae_km1_c(1, nddon_a, 1, ntra);
  [[maybe_unused]] A2<double> dtra_k_c(1, nddon_a, 1, ntra);
  [[maybe_unused]] A2<double> dtra_km1_c(1, nddon_a, 1, ntra);
  [[maybe_unused]] A2<double> deltrad_c(1, nddon_a, 1, ntra);
  [[maybe_unused]] A1<double> ppn_mix_dd_c(1, nddon_a);
  [[maybe_unused]] double factor_env = uninit_value<double>();
  [[maybe_unused]] A2<double> qe_km1_wtrac;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = npnts;
  for (i = 1; i <= _e1; ++i) {
    b_dd_end(i) = false;
  } }
  if ((k == kct)) {
    { const int _e2 = npnts;
    for (i = 1; i <= _e2; ++i) {
      rain_dd(i) = 0.0;
      rain_env(i) = 0.0;
      snow_dd(i) = 0.0;
      snow_env(i) = 0.0;
    } }
  }
  if (l_wtrac_conv) {
    throw std::runtime_error("downd_6a: lines 281-290 not ported (not run in the BOMEX reference)");
  }
  { const int _e3 = npnts;
  for (i = 1; i <= _e3; ++i) {
    if (bwater_k(i)) {
      rain_env(i) = (rain_env(i) + precip_k(i));
    } else {
      snow_env(i) = (snow_env(i) + precip_k(i));
    }
    precip_k(i) = 0.0;
  } }
  if (l_wtrac_conv) {
    throw std::runtime_error("downd_6a: lines 313-326 not ported (not run in the BOMEX reference)");
  }
  { const int _e4 = npnts;
  for (i = 1; i <= _e4; ++i) {
    if (bdd_on(i)) {
      if ((flx_ud_k(i) > 0.0)) {
        factor_env = ((((ddptef * flx_dd_k(i)) / flx_ud_k(i)) * delpk(i)) / 5000.0);
      } else {
        factor_env = ((1.0 * delpk(i)) / 5000.0);
      }
      factor_env = fmin2(factor_env, 1.0);
      if ((factor_env > 0.0)) {
        rain_dd(i) = (rain_dd(i) + (rain_env(i) * factor_env));
        rain_env(i) = (rain_env(i) * ((1.0 - factor_env)));
        snow_dd(i) = (snow_dd(i) + (snow_env(i) * factor_env));
        snow_env(i) = (snow_env(i) * ((1.0 - factor_env)));
      } else {
        rain_env(i) = (rain_env(i) - (rain_dd(i) * factor_env));
        rain_dd(i) = (rain_dd(i) * ((1.0 + factor_env)));
        snow_env(i) = (snow_env(i) - (snow_dd(i) * factor_env));
        snow_dd(i) = (snow_dd(i) * ((1.0 + factor_env)));
      }
      if (l_wtrac_conv) {
        throw std::runtime_error("downd_6a: lines 369-389 not ported (not run in the BOMEX reference)");
      }
    }
  } }
  nddon = 0;
  { const int _e5 = npnts;
  for (i = 1; i <= _e5; ++i) {
    if (bdd_on(i)) {
      nddon = (nddon + 1);
      index1(nddon) = i;
    }
  } }
  if ((nddon > 0)) {
    { const int _e6 = nddon;
    for (i = 1; i <= _e6; ++i) {
      work(i, 1) = thdd_k(index1(i));
      work(i, 2) = qdd_k(index1(i));
      work(i, 3) = the_k(index1(i));
      work(i, 4) = the_km1(index1(i));
      work(i, 5) = qe_k(index1(i));
      work(i, 6) = qe_km1(index1(i));
      work(i, 7) = dthbydt_k(index1(i));
      work(i, 8) = dthbydt_km1(index1(i));
      work(i, 9) = dqbydt_k(index1(i));
      work(i, 10) = dqbydt_km1(index1(i));
      work(i, 11) = flx_dd_k(index1(i));
      work(i, 12) = p_km1(index1(i));
      work(i, 13) = delpk(index1(i));
      work(i, 14) = delpkm1(index1(i));
      work(i, 15) = exk(index1(i));
      work(i, 16) = exkm1(index1(i));
      work(i, 17) = deltd(index1(i));
      work(i, 18) = delqd(index1(i));
      work(i, 19) = amdetk(index1(i));
      work(i, 20) = ekm14(index1(i));
      work(i, 21) = ekm34(index1(i));
      work(i, 22) = rain_dd(index1(i));
      work(i, 23) = snow_dd(index1(i));
      work(i, 24) = cca(index1(i));
      qse_km1_c(i) = qse_km1(index1(i));
      bwork(i, 1) = bdd_start(index1(i));
      bwork(i, 2) = bddwt_k(index1(i));
      bwork(i, 3) = bddwt_km1(index1(i));
      bwork(i, 4) = bdd_on(index1(i));
      bwork(i, 5) = b_dd_end(index1(i));
    } }
    { const int _e7 = nddon;
    for (i = 1; i <= _e7; ++i) {
      ppn_mix_dd_c(i) = ((g * ((rain_dd(index1(i)) + snow_dd(index1(i))))) / flx_dd_k(index1(i)));
    } }
    if (l_tracer) {
      { const int _e8 = ntra;
      for (ktra = 1; ktra <= _e8; ++ktra) {
        { const int _e9 = nddon;
        for (i = 1; i <= _e9; ++i) {
          tradd_k_c(i, ktra) = tradd_k(index1(i), ktra);
          trae_k_c(i, ktra) = trae_k(index1(i), ktra);
          trae_km1_c(i, ktra) = trae_km1(index1(i), ktra);
          dtra_k_c(i, ktra) = dtrabydt_k(index1(i), ktra);
          dtra_km1_c(i, ktra) = dtrabydt_km1(index1(i), ktra);
          deltrad_c(i, ktra) = deltrad(index1(i), ktra);
        } }
      } }
    }
    if (l_wtrac_conv) {
      throw std::runtime_error("downd_6a: lines 471-484 not ported (not run in the BOMEX reference)");
    }
    ddraught_6a(nddon, nddon_a, k, kct, ntra, n_wtrac, l_tracer, &work(1, 1), &work(1, 2), &work(1, 3), &work(1, 4), &work(1, 5), &work(1, 6), ptr(qse_km1_c), &work(1, 7), &work(1, 8), &work(1, 9), &work(1, 10), &work(1, 11), &work(1, 12), &work(1, 13), &work(1, 14), &work(1, 15), &work(1, 16), &work(1, 17), &work(1, 18), &work(1, 19), &work(1, 20), &work(1, 21), &work(1, 22), &work(1, 23), &bwork(1, 1), &bwork(1, 2), &bwork(1, 3), &bwork(1, 4), &bwork(1, 5), ptr(deltrad_c), &work(1, 24), ptr(ppn_mix_dd_c), ptr(tradd_k_c), ptr(trae_k_c), ptr(trae_km1_c), ptr(dtra_k_c), ptr(dtra_km1_c), nullptr);
    { const int _e8 = nddon;
    for (i = 1; i <= _e8; ++i) {
      thdd_k(index1(i)) = work(i, 1);
      qdd_k(index1(i)) = work(i, 2);
      dthbydt_k(index1(i)) = work(i, 7);
      dthbydt_km1(index1(i)) = work(i, 8);
      dqbydt_k(index1(i)) = work(i, 9);
      dqbydt_km1(index1(i)) = work(i, 10);
      flx_dd_k(index1(i)) = work(i, 11);
      rain_dd(index1(i)) = work(i, 22);
      snow_dd(index1(i)) = work(i, 23);
      bdd_start(index1(i)) = bwork(i, 1);
      bddwt_k(index1(i)) = bwork(i, 2);
      bddwt_km1(index1(i)) = bwork(i, 3);
      bdd_on(index1(i)) = bwork(i, 4);
      b_dd_end(index1(i)) = bwork(i, 5);
    } }
    if (l_tracer) {
      { const int _e11 = ntra;
      for (ktra = 1; ktra <= _e11; ++ktra) {
        { const int _e12 = nddon;
        for (i = 1; i <= _e12; ++i) {
          tradd_k(index1(i), ktra) = tradd_k_c(i, ktra);
          dtrabydt_k(index1(i), ktra) = dtra_k_c(i, ktra);
          dtrabydt_km1(index1(i), ktra) = dtra_km1_c(i, ktra);
        } }
      } }
    }
    if (l_wtrac_conv) {
      throw std::runtime_error("downd_6a: lines 543-554 not ported (not run in the BOMEX reference)");
    }
  }
  { const int _e9 = npnts;
  for (i = 1; i <= _e9; ++i) {
    if (((!bdd_on(i)) && (!b_dd_end(i)))) {
      rain_env(i) = (rain_env(i) + rain_dd(i));
      snow_env(i) = (snow_env(i) + snow_dd(i));
      rain_dd(i) = 0.0;
      snow_dd(i) = 0.0;
    }
  } }
  if (l_wtrac_conv) {
    throw std::runtime_error("downd_6a: lines 575-589 not ported (not run in the BOMEX reference)");
  }
  if (l_wtrac_conv) {
    throw std::runtime_error("downd_6a: lines 599-600 not ported (not run in the BOMEX reference)");
  }
  chg_phse(npnts, ptr(rain_env), ptr(snow_env), ptr(dthbydt_km1), ptr(exk), ptr(exkm1), ptr(delpkm1), ptr(the_k), ptr(the_km1), timestep, ptr(cca), nullptr);
  if (l_wtrac_conv) {
    throw std::runtime_error("downd_6a: lines 608-609 not ported (not run in the BOMEX reference)");
  }
  pevp_bcb(npnts, (k - 1), ptr(iccb), ptr(the_km1), ptr(p_km1), ptr(qe_km1), ptr(qse_km1), ptr(delpkm1), ptr(rain_env), ptr(snow_env), ptr(dthbydt_km1), ptr(dqbydt_km1), ptr(exkm1), timestep, ptr(cca));
  if (l_wtrac_conv) {
    throw std::runtime_error("downd_6a: lines 623-627 not ported (not run in the BOMEX reference)");
  }
  { const int _e10 = npnts;
  for (i = 1; i <= _e10; ++i) {
    if (b_dd_end(i)) {
      rain_env(i) = (rain_env(i) + rain_dd(i));
      snow_env(i) = (snow_env(i) + snow_dd(i));
      rain_dd(i) = 0.0;
      snow_dd(i) = 0.0;
    }
  } }
  if (l_wtrac_conv) {
    throw std::runtime_error("downd_6a: lines 645-656 not ported (not run in the BOMEX reference)");
  }
  if ((k == 2)) {
    { const int _e11 = npnts;
    for (i = 1; i <= _e11; ++i) {
      rain(i) = ((rain(i) + rain_dd(i)) + rain_env(i));
      snow(i) = ((snow(i) + snow_dd(i)) + snow_env(i));
    } }
  }
  if (((k == 2) && l_wtrac_conv)) {
    throw std::runtime_error("downd_6a: lines 672-679 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics
