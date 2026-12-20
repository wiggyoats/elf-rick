// ddraught-6a (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/ddraught-6a.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/fortran.hpp"
#include "support/farray.hpp"
#include "support/f2c_rt.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"
#include "science/physics_schemes/um/modules/cv_run_mod.hpp"
#include "science/physics_schemes/um/modules/cv_param_mod.hpp"
#include "science/physics_schemes/um/modules/wtrac_conv_mod.hpp"
#include "science/physics_schemes/um/crs_frzl-crsfrz3c.hpp"
#include "science/physics_schemes/um/satcal-5a.hpp"
#include "science/physics_schemes/um/devap-devap3a.hpp"
#include "science/physics_schemes/um/termdd-termdd2a.hpp"
#include "science/physics_schemes/um/dd_env-ddenv6a.hpp"

namespace lfric::physics {

// ddraught_6a (ddraught-6a.f90 lines 45-509)
void ddraught_6a(int npnts, int np_full, int k, int kct, int ntra, int n_wtrac, lg l_tracer, double* thdd_k_p, double* qdd_k_p, double* the_k_p, double* the_km1_p, double* qe_k_p, double* qe_km1_p, double* qse_km1_p, double* dthbydt_k_p, double* dthbydt_km1_p, double* dqbydt_k_p, double* dqbydt_km1_p, double* flx_dd_k_p, double* p_km1_p, double* delpk_p, double* delpkm1_p, double* exk_p, double* exkm1_p, double* deltd_p, double* delqd_p, double* amdetk_p, double* ekm14_p, double* ekm34_p, double* rain_p, double* snow_p, lg* bdd_start_p, lg* bddwt_k_p, lg* bddwt_km1_p, lg* bdd_on_p, lg* b_dd_end_p, double* deltrad_p, double* cca_p, double* ppn_mix_dd_p, double* tradd_k_p, double* trae_k_p, double* trae_km1_p, double* dtrabydt_k_p, double* dtrabydt_km1_p, void* wtrac_dd2_p) {
  using water_constants_mod::tm;
  using cv_run_mod::pr_melt_frz_opt;
  using cv_param_mod::pr_melt_tdep;
  using cv_param_mod::pr_melt_frz_tdep;
  using wtrac_conv_mod::l_wtrac_conv;
  V1<double> thdd_k{thdd_k_p, 1};
  V1<double> qdd_k{qdd_k_p, 1};
  V1<double> the_k{the_k_p, 1};
  V1<double> the_km1{the_km1_p, 1};
  V1<double> qe_k{qe_k_p, 1};
  V1<double> qe_km1{qe_km1_p, 1};
  V1<double> qse_km1{qse_km1_p, 1};
  V1<double> dthbydt_k{dthbydt_k_p, 1};
  V1<double> dthbydt_km1{dthbydt_km1_p, 1};
  V1<double> dqbydt_k{dqbydt_k_p, 1};
  V1<double> dqbydt_km1{dqbydt_km1_p, 1};
  V1<double> flx_dd_k{flx_dd_k_p, 1};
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
  V1<double> rain{rain_p, 1};
  V1<double> snow{snow_p, 1};
  V1<lg> bdd_start{bdd_start_p, 1};
  V1<lg> bddwt_k{bddwt_k_p, 1};
  V1<lg> bddwt_km1{bddwt_km1_p, 1};
  V1<lg> bdd_on{bdd_on_p, 1};
  V1<lg> b_dd_end{b_dd_end_p, 1};
  V2<double> deltrad{deltrad_p, 1, (npnts), 1};
  V1<double> cca{cca_p, 1};
  V1<double> ppn_mix_dd{ppn_mix_dd_p, 1};
  V2<double> tradd_k{tradd_k_p, 1, (np_full), 1};
  V2<double> trae_k{trae_k_p, 1, (np_full), 1};
  V2<double> trae_km1{trae_km1_p, 1, (np_full), 1};
  V2<double> dtrabydt_k{dtrabydt_k_p, 1, (np_full), 1};
  V2<double> dtrabydt_km1{dtrabydt_km1_p, 1, (np_full), 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "DDRAUGHT_6A";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int ktra = uninit_value<int>();
  [[maybe_unused]] int i_wt = uninit_value<int>();
  [[maybe_unused]] A1<double> thdd_km1(1, npnts);
  [[maybe_unused]] A1<double> qdd_km1(1, npnts);
  [[maybe_unused]] A1<double> qsatdd(1, npnts);
  [[maybe_unused]] A1<double> tdd_km1(1, npnts);
  [[maybe_unused]] A1<double> thdds(1, npnts);
  [[maybe_unused]] A1<double> qdds(1, npnts);
  [[maybe_unused]] A1<double> flx_dd_km1(1, npnts);
  [[maybe_unused]] A1<double> rain_tmp(1, npnts);
  [[maybe_unused]] A1<double> snow_tmp(1, npnts);
  [[maybe_unused]] A2<double> tradd_km1(1, npnts, 1, ntra);
  [[maybe_unused]] A2<double> qdd_km1_wtrac;
  [[maybe_unused]] A2<double> rain_tmp_wtrac;
  [[maybe_unused]] A2<double> snow_tmp_wtrac;
  [[maybe_unused]] double ekm14_plus1 = uninit_value<double>();
  [[maybe_unused]] double ekm34_plus1 = uninit_value<double>();
  [[maybe_unused]] double dnom = uninit_value<double>();
  [[maybe_unused]] double rdnom = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = npnts;
  for (i = 1; i <= _e1; ++i) {
    if (((k == kct) || bdd_start(i))) {
      bddwt_k(i) = ((thdd_k(i) * exk(i)) > tm);
    } else {
      bddwt_k(i) = bddwt_km1(i);
    }
    rain_tmp(i) = rain(i);
    snow_tmp(i) = snow(i);
    ekm14_plus1 = (1.0 + ekm14(i));
    ekm34_plus1 = (1.0 + ekm34(i));
    dnom = (ekm14_plus1 * ekm34_plus1);
    rdnom = (1.0 / dnom);
    thdd_km1(i) = ((((thdd_k(i) + ((ekm14(i) * the_k(i)))) + ((ekm14_plus1 * ekm34(i)) * the_km1(i)))) * rdnom);
    qdd_km1(i) = ((((qdd_k(i) + ((ekm14(i) * qe_k(i)))) + ((ekm14_plus1 * ekm34(i)) * qe_km1(i)))) * rdnom);
    flx_dd_km1(i) = ((flx_dd_k(i) * dnom) * ((1.0 - amdetk(i))));
    tdd_km1(i) = (thdd_km1(i) * exkm1(i));
  } }
  if (l_tracer) {
    { const int _e2 = ntra;
    for (ktra = 1; ktra <= _e2; ++ktra) {
      { const int _e3 = npnts;
      for (i = 1; i <= _e3; ++i) {
        ekm14_plus1 = (1.0 + ekm14(i));
        dnom = (ekm14_plus1 * ((1.0 + ekm34(i))));
        tradd_km1(i, ktra) = ((((tradd_k(i, ktra) + ((ekm14(i) * trae_k(i, ktra)))) + ((ekm14_plus1 * ekm34(i)) * trae_km1(i, ktra)))) / dnom);
      } }
    } }
  }
  if (l_wtrac_conv) {
    throw std::runtime_error("ddraught_6a: lines 304-323 not ported (not run in the BOMEX reference)");
  } else {
    qdd_km1_wtrac = A2<double>(1, 1, 1, 1);
  }
  if (((pr_melt_frz_opt == pr_melt_tdep) || (pr_melt_frz_opt == pr_melt_frz_tdep))) {
    { const int _e2 = npnts;
    for (i = 1; i <= _e2; ++i) {
      bddwt_km1(i) = ((thdd_km1(i) * exkm1(i)) > tm);
    } }
  } else {
    throw std::runtime_error("ddraught_6a: lines 341-347 not ported (not run in the BOMEX reference)");
  }
  if (l_wtrac_conv) {
    throw std::runtime_error("ddraught_6a: lines 357-357 not ported (not run in the BOMEX reference)");
  }
  crs_frzl(npnts, ptr(bddwt_km1), ptr(exk), ptr(exkm1), ptr(flx_dd_km1), ptr(thdd_k), ptr(thdd_km1), ptr(rain), ptr(snow), nullptr);
  if (l_wtrac_conv) {
    throw std::runtime_error("ddraught_6a: lines 365-366 not ported (not run in the BOMEX reference)");
  }
  { const int _e3 = npnts;
  for (i = 1; i <= _e3; ++i) {
    tdd_km1(i) = (thdd_km1(i) * exkm1(i));
  } }
  satcal(npnts, ptr(thdd_km1), ptr(p_km1), ptr(exkm1), ptr(qdd_km1), ptr(the_km1), ptr(qse_km1), ptr(qdds), ptr(thdds));
  qsat(ptr(qsatdd), ptr(tdd_km1), ptr(p_km1), npnts);
  devap(npnts, ptr(bddwt_km1), ptr(thdd_k), ptr(thdds), ptr(qdds), ptr(flx_dd_km1), ptr(exk), ptr(exkm1), ptr(qsatdd), ptr(delpkm1), ptr(cca), ptr(p_km1), ptr(thdd_km1), ptr(qdd_km1), ptr(rain), ptr(snow));
  if (l_wtrac_conv) {
    throw std::runtime_error("ddraught_6a: lines 397-405 not ported (not run in the BOMEX reference)");
  }
  termdd(npnts, k, ptr(bdd_start), ptr(thdd_km1), ptr(qdd_km1), ptr(the_km1), ptr(qe_km1), ptr(ppn_mix_dd), ptr(b_dd_end), ptr(bdd_on));
  dd_env_6a(npnts, np_full, ntra, n_wtrac, l_tracer, ptr(b_dd_end), ptr(bdd_start), ptr(bdd_on), ptr(thdd_k), ptr(thdd_km1), ptr(qdd_k), ptr(qdd_km1), ptr(the_k), ptr(the_km1), ptr(qe_k), ptr(qe_km1), ptr(flx_dd_k), ptr(flx_dd_km1), ptr(delpk), ptr(delpkm1), ptr(deltd), ptr(delqd), ptr(amdetk), ptr(ekm14), ptr(tradd_k), ptr(tradd_km1), ptr(trae_k), ptr(trae_km1), ptr(deltrad), ptr(qdd_km1_wtrac), ptr(dthbydt_k), ptr(dthbydt_km1), ptr(dqbydt_k), ptr(dqbydt_km1), ptr(dtrabydt_k), ptr(dtrabydt_km1), nullptr);
  if (l_wtrac_conv) {
    throw std::runtime_error("ddraught_6a: lines 437-444 not ported (not run in the BOMEX reference)");
  }
  { const int _e4 = npnts;
  for (i = 1; i <= _e4; ++i) {
    bdd_start(i) = false;
    if ((!bdd_on(i))) {
      rain(i) = rain_tmp(i);
      snow(i) = snow_tmp(i);
    }
    if (b_dd_end(i)) bdd_on(i) = false;
  } }
  if ((k > 2)) {
    { const int _e5 = npnts;
    for (i = 1; i <= _e5; ++i) {
      if (bdd_on(i)) {
        thdd_k(i) = thdd_km1(i);
        qdd_k(i) = qdd_km1(i);
        flx_dd_k(i) = flx_dd_km1(i);
      }
    } }
    if (l_tracer) {
      { const int _e8 = ntra;
      for (ktra = 1; ktra <= _e8; ++ktra) {
        { const int _e9 = npnts;
        for (i = 1; i <= _e9; ++i) {
          if (bdd_on(i)) {
            tradd_k(i, ktra) = tradd_km1(i, ktra);
          }
        } }
      } }
    }
    if (l_wtrac_conv) {
      throw std::runtime_error("ddraught_6a: lines 484-490 not ported (not run in the BOMEX reference)");
    }
  }
  if (l_wtrac_conv) {
  }
  return;
}

}  // namespace lfric::physics
