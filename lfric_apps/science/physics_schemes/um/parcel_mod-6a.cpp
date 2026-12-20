// parcel_mod-6a (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/parcel_mod-6a.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/fortran.hpp"
#include "support/farray.hpp"
#include "support/f2c_rt.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/cv_run_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/cv_param_mod.hpp"
#include "science/physics_schemes/um/modules/wtrac_conv_mod.hpp"
#include "science/physics_schemes/um/thetar_mod-6a.hpp"
#include "science/physics_schemes/um/thp_det_mod-6a.hpp"
#include "science/physics_schemes/um/det_rate_mod-6a.hpp"
#include "science/physics_schemes/um/cloud_w_mod-6a.hpp"

namespace lfric::physics {

// parcel_6a (parcel_mod-6a.f90 lines 49-639)
void parcel_6a(int k, int npnts, int np_full, int nlev, int ntra, int trlev, int n_wtrac, int ad_on, int new_termc, int* start_lev_p, double* pk_p, double* pkp1_p, double* delpkp1_p, double* exk_p, double* exkp1_p, double* thek_p, double* thekp1_p, double* qek_p, double* qekp1_p, double* qclek_p, double* qclekp1_p, double* qcfek_p, double* qcfekp1_p, double* qsekp1_p, double* thpk_p, double* qpk_p, double* qclpk_p, double* qcfpk_p, double* rbuoyk_p, double* rbuoykp1_p, double* rbuoyukp1_p, double* watldek_p, double* watldekp1_p, double* watldpk_p, double* watldpkp1_p, double* qlkp1_p, double* qfkp1_p, double* frezkp1_p, double* ekp14_p, double* ekp34_p, double* amdetk_p, double* flxk_p, double* flx_init_p, double* uek_p, double* uekp1_p, double* vek_p, double* vekp1_p, double* upk_p, double* vpk_p, double* trae_p, void* wtrac_e_p, lg l_q_interact, lg l_mom_gk, lg l_tracer, lg* bgmk_p, lg* bgmkp1_p, lg* bwk_p, lg* bwkp1_p, lg* bland_p, int* lcbase_p, int* lctop_p, double* thpkp1_p, double* qpkp1_p, double* qclpkp1_p, double* qcfpkp1_p, double* tcw_p, double* depth_p, double* cclwp_p, double* lcca_p, lg* bterm_p, lg* blatent_p, double* xsbmin_p, double* trap_p, void* wtrac_p_p, int* iccb_p, int* icct_p, double* prekp1_p, double* thrk_p, double* qrk_p, double* qrk_wtrac_p, double* deltak_p, double* flxkp1_p, double* flxkp12_p, double* cca_p, double* ccwkp1_p, double* upkp1_p, double* vpkp1_p, int* idx_p, int ni) {
  using cv_run_mod::r_det;
  using cv_run_mod::cpress_term;
  using water_constants_mod::lc;
  using water_constants_mod::lf;
  using planet_constants_mod::ls;
  using planet_constants_mod::cp;
  using cv_param_mod::term_undil;
  using wtrac_conv_mod::l_wtrac_conv;
  V1<int> start_lev{start_lev_p, 1};
  V1<double> pk{pk_p, 1};
  V1<double> pkp1{pkp1_p, 1};
  V1<double> delpkp1{delpkp1_p, 1};
  V1<double> exk{exk_p, 1};
  V1<double> exkp1{exkp1_p, 1};
  V1<double> thek{thek_p, 1};
  V1<double> thekp1{thekp1_p, 1};
  V1<double> qek{qek_p, 1};
  V1<double> qekp1{qekp1_p, 1};
  V1<double> qclek{qclek_p, 1};
  V1<double> qclekp1{qclekp1_p, 1};
  V1<double> qcfek{qcfek_p, 1};
  V1<double> qcfekp1{qcfekp1_p, 1};
  V1<double> qsekp1{qsekp1_p, 1};
  V1<double> thpk{thpk_p, 1};
  V1<double> qpk{qpk_p, 1};
  V1<double> qclpk{qclpk_p, 1};
  V1<double> qcfpk{qcfpk_p, 1};
  V1<double> rbuoyk{rbuoyk_p, 1};
  V1<double> rbuoykp1{rbuoykp1_p, 1};
  V1<double> rbuoyukp1{rbuoyukp1_p, 1};
  V1<double> watldek{watldek_p, 1};
  V1<double> watldekp1{watldekp1_p, 1};
  V1<double> watldpk{watldpk_p, 1};
  V1<double> watldpkp1{watldpkp1_p, 1};
  V1<double> qlkp1{qlkp1_p, 1};
  V1<double> qfkp1{qfkp1_p, 1};
  V1<double> frezkp1{frezkp1_p, 1};
  V1<double> ekp14{ekp14_p, 1};
  V1<double> ekp34{ekp34_p, 1};
  V1<double> amdetk{amdetk_p, 1};
  V1<double> flxk{flxk_p, 1};
  V1<double> flx_init{flx_init_p, 1};
  V1<double> uek{uek_p, 1};
  V1<double> uekp1{uekp1_p, 1};
  V1<double> vek{vek_p, 1};
  V1<double> vekp1{vekp1_p, 1};
  V1<double> upk{upk_p, 1};
  V1<double> vpk{vpk_p, 1};
  V3<double> trae{trae_p, 1, (np_full), 1, (trlev), 1};
  V1<lg> bgmk{bgmk_p, 1};
  V1<lg> bgmkp1{bgmkp1_p, 1};
  V1<lg> bwk{bwk_p, 1};
  V1<lg> bwkp1{bwkp1_p, 1};
  V1<lg> bland{bland_p, 1};
  V1<int> lcbase{lcbase_p, 1};
  V1<int> lctop{lctop_p, 1};
  V1<double> thpkp1{thpkp1_p, 1};
  V1<double> qpkp1{qpkp1_p, 1};
  V1<double> qclpkp1{qclpkp1_p, 1};
  V1<double> qcfpkp1{qcfpkp1_p, 1};
  V1<double> tcw{tcw_p, 1};
  V1<double> depth{depth_p, 1};
  V1<double> cclwp{cclwp_p, 1};
  V1<double> lcca{lcca_p, 1};
  V1<lg> bterm{bterm_p, 1};
  V1<lg> blatent{blatent_p, 1};
  V1<double> xsbmin{xsbmin_p, 1};
  V3<double> trap{trap_p, 1, (np_full), 1, (nlev), 1};
  V1<int> iccb{iccb_p, 1};
  V1<int> icct{icct_p, 1};
  V1<double> prekp1{prekp1_p, 1};
  V1<double> thrk{thrk_p, 1};
  V1<double> qrk{qrk_p, 1};
  V2<double> qrk_wtrac{qrk_wtrac_p, 1, (npnts), 1};
  V1<double> deltak{deltak_p, 1};
  V1<double> flxkp1{flxkp1_p, 1};
  V1<double> flxkp12{flxkp12_p, 1};
  V1<double> cca{cca_p, 1};
  V1<double> ccwkp1{ccwkp1_p, 1};
  V1<double> upkp1{upkp1_p, 1};
  V1<double> vpkp1{vpkp1_p, 1};
  V1<int> idx{idx_p, 1};
  const double tiny_value_condensate = 1.0e-18;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "PARCEL_6A";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int m = uninit_value<int>();
  [[maybe_unused]] int ndet = uninit_value<int>();
  [[maybe_unused]] int ktra = uninit_value<int>();
  [[maybe_unused]] int i_wt = uninit_value<int>();
  [[maybe_unused]] A1<int> index1(1, npnts);
  [[maybe_unused]] double factor1 = uninit_value<double>();
  [[maybe_unused]] double factor2 = uninit_value<double>();
  [[maybe_unused]] A1<lg> bdetk(1, npnts);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = ni;
  for (m = 1; m <= _e1; ++m) {
    i = idx(m);
    if ((ad_on == 1)) {
      xsbmin(i) = ((r_det * rbuoyk(i)) + (((1 - r_det)) * rbuoykp1(i)));
      xsbmin(i) = fmax2(xsbmin(i), 0.0);
    }
    bdetk(i) = (rbuoykp1(i) < xsbmin(i));
  } }
  { const int _e2 = ni;
  for (m = 1; m <= _e2; ++m) {
    i = idx(m);
    deltak(i) = 0.0;
    thrk(i) = 0.0;
    qrk(i) = 0.0;
  } }
  if (l_wtrac_conv) {
    throw std::runtime_error("parcel_6a: lines 386-392 not ported (not run in the BOMEX reference)");
  }
  ndet = 0;
  { const int _e3 = ni;
  for (m = 1; m <= _e3; ++m) {
    i = idx(m);
    if (bdetk(i)) {
      ndet = (ndet + 1);
      index1(ndet) = i;
    }
  } }
  if ((ndet > 0)) {
    { const int _e4 = ndet;
    for (m = 1; m <= _e4; ++m) {
      i = index1(m);
      deltak(i) = 0.0;
      thrk(i) = 0.0;
      qrk(i) = 0.0;
    } }
    thetar_6a(npnts, ptr(exk), ptr(exkp1), ptr(pk), ptr(thek), ptr(thekp1), ptr(qek), ptr(qekp1), ptr(qpk), ptr(watldek), ptr(watldekp1), ptr(watldpk), ptr(watldpkp1), ptr(bwk), ptr(bgmk), ptr(thrk), ptr(qrk), ptr(index1), ndet);
    thp_det_6a(npnts, ptr(exkp1), ptr(pkp1), ptr(thekp1), ptr(qekp1), ptr(watldekp1), ptr(watldpkp1), ptr(xsbmin), ptr(bwkp1), ptr(bgmkp1), ptr(qpkp1), ptr(thpkp1), ptr(index1), ndet);
    det_rate_6a(npnts, ptr(exkp1), ptr(thek), ptr(thekp1), ptr(thpk), ptr(thpkp1), ptr(thrk), ptr(qek), ptr(qekp1), ptr(qpk), ptr(qpkp1), ptr(qrk), ptr(qlkp1), ptr(qfkp1), ptr(frezkp1), ptr(ekp14), ptr(ekp34), ptr(deltak), ptr(index1), ndet);
  }
  { const int _e5 = ni;
  for (m = 1; m <= _e5; ++m) {
    i = idx(m);
    flxkp1(i) = ((((((1.0 - amdetk(i))) * ((1.0 - deltak(i)))) * ((1.0 + ekp14(i)))) * ((1.0 + ekp34(i)))) * flxk(i));
    bterm(i) = (((bterm(i) || ((flxkp1(i) < (0.05 * flx_init(i))))) || ((deltak(i) >= 0.95))) || (((k + 1) == nlev)));
    if ((new_termc == term_undil)) {
      bterm(i) = (bterm(i) || ((rbuoyukp1(i) < 0.0)));
    }
  } }
  { const int _e6 = ni;
  for (m = 1; m <= _e6; ++m) {
    i = idx(m);
    if (bterm(i)) {
      bterm(i) = true;
      flxkp1(i) = 0.0;
      flxkp12(i) = 0.0;
      thpkp1(i) = 0.0;
      qpkp1(i) = 0.0;
      qclpkp1(i) = 0.0;
      qcfpkp1(i) = 0.0;
      thrk(i) = thpk(i);
      qrk(i) = qpk(i);
      deltak(i) = 1.0;
      if (l_tracer) {
        { const int _e7 = ntra;
        for (ktra = 1; ktra <= _e7; ++ktra) {
          trap(i, (k + 1), ktra) = 0.0;
        } }
      }
      if (l_mom_gk) {
        upkp1(i) = 0.0;
        vpkp1(i) = 0.0;
      }
    } else {
      factor1 = (1.0 / ((((1.0 + ekp14(i))) * ((1.0 + ekp34(i))))));
      factor2 = (factor1 / ((1.0 - deltak(i))));
      flxkp12(i) = (((((1.0 - amdetk(i))) * ((1.0 - deltak(i)))) * ((1.0 + ekp14(i)))) * flxk(i));
      thpkp1(i) = ((((((thpk(i) - (deltak(i) * thrk(i))) + ((((1.0 - deltak(i))) * ekp14(i)) * thek(i))) + (((((1.0 - deltak(i))) * ((1.0 + ekp14(i)))) * ekp34(i)) * thekp1(i)))) * factor2) + (((((lc * qlkp1(i)) + (ls * qfkp1(i))) + (lf * frezkp1(i)))) / ((cp * exkp1(i)))));
      qpkp1(i) = (((((((qpk(i) - (deltak(i) * qrk(i))) + ((((1.0 - deltak(i))) * ekp14(i)) * qek(i))) + (((((1.0 - deltak(i))) * ((1.0 + ekp14(i)))) * ekp34(i)) * qekp1(i)))) * factor2) - qlkp1(i)) - qfkp1(i));
      if (l_q_interact) {
        qclpkp1(i) = ((((((qclpk(i) + (ekp14(i) * qclek(i))) + ((((1.0 + ekp14(i))) * ekp34(i)) * qclekp1(i)))) * factor1) + qlkp1(i)) - frezkp1(i));
        qcfpkp1(i) = ((((((qcfpk(i) + (ekp14(i) * qcfek(i))) + ((((1.0 + ekp14(i))) * ekp34(i)) * qcfekp1(i)))) * factor1) + qfkp1(i)) + frezkp1(i));
      } else {
        qclpkp1(i) = (((qclpk(i) * factor1) + qlkp1(i)) - frezkp1(i));
        qcfpkp1(i) = (((qcfpk(i) * factor1) + qfkp1(i)) + frezkp1(i));
      }
      if ((std::abs(qclpkp1(i)) < tiny_value_condensate)) qclpkp1(i) = 0.0;
      if ((std::abs(qcfpkp1(i)) < tiny_value_condensate)) qcfpkp1(i) = 0.0;
      blatent(i) = (((blatent(i) || (qlkp1(i) > 0.0)) || (qfkp1(i) > 0.0)));
      if (l_mom_gk) {
        upkp1(i) = (((((upk(i) + (ekp14(i) * uek(i))) + ((((1.0 + ekp14(i))) * ekp34(i)) * uekp1(i)))) * factor1) - ((cpress_term * ((uek(i) - uekp1(i)))) / ((1.0 + ekp34(i)))));
        vpkp1(i) = (((((vpk(i) + (ekp14(i) * vek(i))) + ((((1.0 + ekp14(i))) * ekp34(i)) * vekp1(i)))) * factor1) - ((cpress_term * ((vek(i) - vekp1(i)))) / ((1.0 + ekp34(i)))));
      }
      if (l_tracer) {
        { const int _e8 = ntra;
        for (ktra = 1; ktra <= _e8; ++ktra) {
          trap(i, (k + 1), ktra) = ((((trap(i, k, ktra) + (ekp14(i) * trae(i, k, ktra))) + ((((1.0 + ekp14(i))) * ekp34(i)) * trae(i, (k + 1), ktra)))) * factor1);
        } }
      }
    }
  } }
  if (l_wtrac_conv) {
    throw std::runtime_error("parcel_6a: lines 600-602 not ported (not run in the BOMEX reference)");
  }
  if (l_wtrac_conv) {
    throw std::runtime_error("parcel_6a: lines 616-617 not ported (not run in the BOMEX reference)");
  }
  cloud_w_6a(k, npnts, ptr(start_lev), ptr(flxkp1), ptr(qclpk), ptr(qcfpk), ptr(qsekp1), ptr(delpkp1), ptr(bwkp1), ptr(bland), ptr(bterm), l_q_interact, ptr(lcbase), ptr(lctop), ptr(qclpkp1), ptr(qcfpkp1), ptr(tcw), ptr(depth), ptr(cclwp), ptr(lcca), ptr(iccb), ptr(icct), ptr(prekp1), ptr(cca), ptr(ccwkp1), ptr(idx), ni);
  if (l_wtrac_conv) {
    throw std::runtime_error("parcel_6a: lines 632-633 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics
