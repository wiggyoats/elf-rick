// dd_all_call-ddacall6a (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/dd_all_call-ddacall6a.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/fortran.hpp"
#include "support/farray.hpp"
#include "support/f2c_rt.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/wtrac_conv_mod.hpp"
#include "science/physics_schemes/um/modules/cv_stash_flg_mod.hpp"
#include "science/physics_schemes/um/flx_init-flxini6a.hpp"
#include "science/physics_schemes/um/layer_dd-layerd6a.hpp"
#include "science/physics_schemes/um/dd_init-ddinit6a.hpp"
#include "science/physics_schemes/um/downd-downd6a.hpp"

namespace lfric::physics {

// dd_all_call_6a (dd_all_call-ddacall6a.f90 lines 29-676)
void dd_all_call_6a(int npnts, int npossdd, int klev, int nlev, int trlev, int ntra, int n_wtrac, int* kterm_p, int* iccb_p, int* icct_p, int* index1_p, lg l_tracer, lg* bwater_p, double* exner_layer_centres_p, double* exner_layer_boundaries_p, double* p_layer_centres_p, double* p_layer_boundaries_p, double* pstar_p, double* recip_pstar_p, double timestep, double* cca_p, double* thp_p, double* qp_p, double* the_p, double* qe_p, double* qse_p, double* trap_p, double* trae_p, double* flx_p, double* precip_p, double* dthbydt_p, double* dqbydt_p, double* dtrabydt_p, double* rain_p, double* snow_p, double* rain_3d_p, double* snow_3d_p, void* wtrac_p_p, void* wtrac_e_p, double* dd_flux_p, double* entrain_dwn_p, double* detrain_dwn_p, double* dt_dd_p, double* dq_dd_p) {
  using cv_stash_flg_mod::flg_dwn_flx;
  using cv_stash_flg_mod::flg_entr_dwn;
  using cv_stash_flg_mod::flg_detr_dwn;
  using wtrac_conv_mod::l_wtrac_conv;
  V1<int> kterm{kterm_p, 1};
  V1<int> iccb{iccb_p, 1};
  V1<int> icct{icct_p, 1};
  V1<int> index1{index1_p, 1};
  V2<lg> bwater{bwater_p, 1, (npnts), 2};
  V2<double> exner_layer_centres{exner_layer_centres_p, 1, (npnts), 0};
  V2<double> exner_layer_boundaries{exner_layer_boundaries_p, 1, (npnts), 0};
  V2<double> p_layer_centres{p_layer_centres_p, 1, (npnts), 0};
  V2<double> p_layer_boundaries{p_layer_boundaries_p, 1, (npnts), 0};
  V1<double> pstar{pstar_p, 1};
  V1<double> recip_pstar{recip_pstar_p, 1};
  V1<double> cca{cca_p, 1};
  V2<double> thp{thp_p, 1, (npnts), 1};
  V2<double> qp{qp_p, 1, (npnts), 1};
  V2<double> the{the_p, 1, (npnts), 1};
  V2<double> qe{qe_p, 1, (npnts), 1};
  V2<double> qse{qse_p, 1, (npnts), 1};
  V3<double> trap{trap_p, 1, (npnts), 1, (nlev), 1};
  V3<double> trae{trae_p, 1, (npnts), 1, (trlev), 1};
  V2<double> flx{flx_p, 1, (npnts), 1};
  V2<double> precip{precip_p, 1, (npnts), 1};
  V2<double> dthbydt{dthbydt_p, 1, (npnts), 1};
  V2<double> dqbydt{dqbydt_p, 1, (npnts), 1};
  V3<double> dtrabydt{dtrabydt_p, 1, (npnts), 1, (nlev), 1};
  V1<double> rain{rain_p, 1};
  V1<double> snow{snow_p, 1};
  V2<double> rain_3d{rain_3d_p, 1, (npnts), 1};
  V2<double> snow_3d{snow_3d_p, 1, (npnts), 1};
  V2<double> dd_flux{dd_flux_p, 1, (npnts), 1};
  V2<double> entrain_dwn{entrain_dwn_p, 1, (npnts), 1};
  V2<double> detrain_dwn{detrain_dwn_p, 1, (npnts), 1};
  V2<double> dt_dd{dt_dd_p, 1, (npnts), 1};
  V2<double> dq_dd{dq_dd_p, 1, (npnts), 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "DD_ALL_CALL_6A";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int i2 = uninit_value<int>();
  [[maybe_unused]] int ktra = uninit_value<int>();
  [[maybe_unused]] int i_wt = uninit_value<int>();
  [[maybe_unused]] int ndd = uninit_value<int>();
  [[maybe_unused]] int nddon_tmp = uninit_value<int>();
  [[maybe_unused]] A1<lg> bddi(1, npnts);
  [[maybe_unused]] A1<lg> bdd_start(1, npnts);
  [[maybe_unused]] A1<lg> bddwt_k(1, npnts);
  [[maybe_unused]] A1<lg> bddwt_km1(1, npnts);
  [[maybe_unused]] A1<lg> bdd_on(1, npnts);
  [[maybe_unused]] A1<double> flx_strt(1, npnts);
  [[maybe_unused]] A1<int> iccb_c(1, npossdd);
  [[maybe_unused]] A1<int> kmin(1, npossdd);
  [[maybe_unused]] A1<lg> bwater_k_c(1, npossdd);
  [[maybe_unused]] A1<lg> bddi_c(1, npossdd);
  [[maybe_unused]] A1<lg> bdd_start_c(1, npossdd);
  [[maybe_unused]] A1<lg> bddwt_k_c(1, npossdd);
  [[maybe_unused]] A1<lg> bddwt_km1_c(1, npossdd);
  [[maybe_unused]] A1<lg> bdd_on_c(1, npossdd);
  [[maybe_unused]] A1<double> exner_km12_c(1, npossdd);
  [[maybe_unused]] A1<double> exner_kp12_c(1, npossdd);
  [[maybe_unused]] A1<double> exner_km32_c(1, npossdd);
  [[maybe_unused]] A1<double> pk(1, npossdd);
  [[maybe_unused]] A1<double> p_km1(1, npossdd);
  [[maybe_unused]] A1<double> exk(1, npossdd);
  [[maybe_unused]] A1<double> exkm1(1, npossdd);
  [[maybe_unused]] A1<double> delpk(1, npossdd);
  [[maybe_unused]] A1<double> delpkm1(1, npossdd);
  [[maybe_unused]] A1<double> amdetk(1, npossdd);
  [[maybe_unused]] A1<double> ekm14(1, npossdd);
  [[maybe_unused]] A1<double> ekm34(1, npossdd);
  [[maybe_unused]] A1<double> precip_k_c(1, npossdd);
  [[maybe_unused]] A1<double> q_k_c(1, npossdd);
  [[maybe_unused]] A1<double> th_k_c(1, npossdd);
  [[maybe_unused]] A2<double> tra_k_c(1, npossdd, 1, ntra);
  [[maybe_unused]] A1<double> pstar_c(1, npossdd);
  [[maybe_unused]] A1<double> recip_pstar_c(1, npossdd);
  [[maybe_unused]] A2<double> p_layer_centres_c(1, npossdd, 0, (klev + 1));
  [[maybe_unused]] A2<double> p_layer_boundaries_c(1, npossdd, 0, klev);
  [[maybe_unused]] A2<double> exner_layer_centres_c(1, npossdd, 0, klev);
  [[maybe_unused]] A1<double> dthbydt_k_c(1, npossdd);
  [[maybe_unused]] A1<double> dthbydt_km1_c(1, npossdd);
  [[maybe_unused]] A1<double> dqbydt_k_c(1, npossdd);
  [[maybe_unused]] A1<double> dqbydt_km1_c(1, npossdd);
  [[maybe_unused]] A2<double> dtra_k_c(1, npossdd, 1, ntra);
  [[maybe_unused]] A2<double> dtra_km1_c(1, npossdd, 1, ntra);
  [[maybe_unused]] A1<double> deltd(1, npossdd);
  [[maybe_unused]] A1<double> delqd(1, npossdd);
  [[maybe_unused]] A2<double> deltrad(1, npossdd, 1, ntra);
  [[maybe_unused]] A1<double> qdd_k(1, npossdd);
  [[maybe_unused]] A1<double> thdd_k(1, npossdd);
  [[maybe_unused]] A2<double> tradd_k(1, npossdd, 1, ntra);
  [[maybe_unused]] A1<double> flx_dd_k(1, npnts);
  [[maybe_unused]] A1<double> flx_dd_k_c(1, npossdd);
  [[maybe_unused]] A1<double> qe_k_c(1, npossdd);
  [[maybe_unused]] A1<double> qe_km1_c(1, npossdd);
  [[maybe_unused]] A1<double> qse_k_c(1, npossdd);
  [[maybe_unused]] A1<double> qse_km1_c(1, npossdd);
  [[maybe_unused]] A1<double> the_k_c(1, npossdd);
  [[maybe_unused]] A1<double> the_km1_c(1, npossdd);
  [[maybe_unused]] A2<double> trae_k_c(1, npossdd, 1, ntra);
  [[maybe_unused]] A2<double> trae_km1_c(1, npossdd, 1, ntra);
  [[maybe_unused]] A1<double> rain_c(1, npossdd);
  [[maybe_unused]] A1<double> snow_c(1, npossdd);
  [[maybe_unused]] A1<double> flx_ud_k_c(1, npossdd);
  [[maybe_unused]] A1<double> rain_env(1, npossdd);
  [[maybe_unused]] A1<double> snow_env(1, npossdd);
  [[maybe_unused]] A1<double> rain_dd(1, npossdd);
  [[maybe_unused]] A1<double> snow_dd(1, npossdd);
  [[maybe_unused]] A1<double> flx_strt_c(1, npossdd);
  [[maybe_unused]] A1<double> cca_c(1, npossdd);
  [[maybe_unused]] A1<double> lr_ud_ref(1, npossdd);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  ndd = npossdd;
  if (l_wtrac_conv) {
    if (wtrac_conv_mod::l_wtrac_conv) throw std::runtime_error("dd_all_call_6a: water tracers not ported");
    if (wtrac_conv_mod::l_wtrac_conv) throw std::runtime_error("dd_all_call_6a: water tracers not ported");
  }
  { const int _e1 = klev;
  for (k = 0; k <= _e1; ++k) {
    { const int _e2 = ndd;
    for (i = 1; i <= _e2; ++i) {
      p_layer_centres_c(i, k) = p_layer_centres(index1(i), k);
      exner_layer_centres_c(i, k) = exner_layer_centres(index1(i), k);
      p_layer_boundaries_c(i, k) = p_layer_boundaries(index1(i), k);
    } }
  } }
  { const int _e3 = npnts;
  for (i = 1; i <= _e3; ++i) {
    bddi(i) = false;
    bdd_start(i) = false;
    bddwt_k(i) = false;
    bddwt_km1(i) = false;
    bdd_on(i) = false;
  } }
  { const int _e4 = ndd;
  for (i2 = 1; i2 <= _e4; ++i2) {
    bddi(index1(i2)) = true;
  } }
  flx_init_6a(npnts, klev, ptr(iccb), ptr(icct), ptr(flx), ptr(flx_dd_k), ptr(bddi), ptr(flx_strt));
  { const int _e5 = ndd;
  for (i = 1; i <= _e5; ++i) {
    flx_dd_k_c(i) = flx_dd_k(index1(i));
    flx_strt_c(i) = flx_strt(index1(i));
    pstar_c(i) = pstar(index1(i));
    recip_pstar_c(i) = recip_pstar(index1(i));
    iccb_c(i) = iccb(index1(i));
    bdd_start_c(i) = bdd_start(index1(i));
    rain_c(i) = rain(index1(i));
    snow_c(i) = snow(index1(i));
    bddwt_k_c(i) = bddwt_k(index1(i));
    bddwt_km1_c(i) = bddwt_km1(index1(i));
    bdd_on_c(i) = bdd_on(index1(i));
    cca_c(i) = cca(index1(i));
    lr_ud_ref(i) = 0.0;
    bddi_c(i) = false;
  } }
  if (l_wtrac_conv) {
    { const int _e6 = n_wtrac;
    for (i_wt = 1; i_wt <= _e6; ++i_wt) {
      { const int _e7 = ndd;
      for (i = 1; i <= _e7; ++i) {
        /* F2C-UNSUPPORTED (line 402): call of non-name */
        throw std::runtime_error("dd_all_call_6a: line 402 not ported (call of non-name)");
        /* F2C-UNSUPPORTED (line 403): call of non-name */
        throw std::runtime_error("dd_all_call_6a: line 403 not ported (call of non-name)");
      } }
    } }
  }
  { const int _e8 = 2; const int _s9 = (-1);
  for (k = klev; _s9 > 0 ? k <= _e8 : k >= _e8; k += _s9) {
    { const int _e10 = ndd;
    for (i = 1; i <= _e10; ++i) {
      if ((kterm(index1(i)) == k)) {
        bddi_c(i) = true;
      }
      th_k_c(i) = thp(index1(i), k);
      q_k_c(i) = qp(index1(i), k);
      the_k_c(i) = the(index1(i), k);
      the_km1_c(i) = the(index1(i), (k - 1));
      qe_k_c(i) = qe(index1(i), k);
      qe_km1_c(i) = qe(index1(i), (k - 1));
      qse_k_c(i) = qse(index1(i), k);
      qse_km1_c(i) = qse(index1(i), (k - 1));
      dthbydt_k_c(i) = dthbydt(index1(i), k);
      dthbydt_km1_c(i) = dthbydt(index1(i), (k - 1));
      dqbydt_k_c(i) = dqbydt(index1(i), k);
      dqbydt_km1_c(i) = dqbydt(index1(i), (k - 1));
      exner_km12_c(i) = exner_layer_boundaries(index1(i), (k - 1));
      exner_kp12_c(i) = exner_layer_boundaries(index1(i), k);
      exner_km32_c(i) = exner_layer_boundaries(index1(i), (k - 2));
      precip_k_c(i) = precip(index1(i), k);
      flx_ud_k_c(i) = flx(index1(i), k);
      bwater_k_c(i) = bwater(index1(i), k);
    } }
    if (l_tracer) {
      { const int _e11 = ntra;
      for (ktra = 1; ktra <= _e11; ++ktra) {
        { const int _e12 = ndd;
        for (i = 1; i <= _e12; ++i) {
          tra_k_c(i, ktra) = trap(index1(i), k, ktra);
          trae_k_c(i, ktra) = trae(index1(i), k, ktra);
          trae_km1_c(i, ktra) = trae(index1(i), (k - 1), ktra);
          dtra_k_c(i, ktra) = dtrabydt(index1(i), k, ktra);
          dtra_km1_c(i, ktra) = dtrabydt(index1(i), (k - 1), ktra);
        } }
      } }
    }
    if (l_wtrac_conv) {
      { const int _e13 = n_wtrac;
      for (i_wt = 1; i_wt <= _e13; ++i_wt) {
        { const int _e14 = ndd;
        for (i = 1; i <= _e14; ++i) {
          /* F2C-UNSUPPORTED (line 463): call of non-name */
          throw std::runtime_error("dd_all_call_6a: line 463 not ported (call of non-name)");
          /* F2C-UNSUPPORTED (line 464): call of non-name */
          throw std::runtime_error("dd_all_call_6a: line 464 not ported (call of non-name)");
          /* F2C-UNSUPPORTED (line 465): call of non-name */
          throw std::runtime_error("dd_all_call_6a: line 465 not ported (call of non-name)");
          /* F2C-UNSUPPORTED (line 466): call of non-name */
          throw std::runtime_error("dd_all_call_6a: line 466 not ported (call of non-name)");
          /* F2C-UNSUPPORTED (line 467): call of non-name */
          throw std::runtime_error("dd_all_call_6a: line 467 not ported (call of non-name)");
          /* F2C-UNSUPPORTED (line 468): call of non-name */
          throw std::runtime_error("dd_all_call_6a: line 468 not ported (call of non-name)");
        } }
      } }
    }
    { const int _e15 = ndd;
    for (i = 1; i <= _e15; ++i) {
      if ((k < iccb_c(i))) bddi_c(i) = false;
    } }
    if ((k != klev)) {
      { const int _e16 = ndd;
      for (i = 1; i <= _e16; ++i) {
        if ((kterm(index1(i)) == k)) {
          kmin(i) = (klev + 1);
        }
      } }
    }
    layer_dd_6a(ndd, k, klev, ptr(the_k_c), ptr(the_km1_c), ptr(flx_strt_c), ptr(p_layer_centres_c), ptr(p_layer_boundaries_c), ptr(exner_layer_centres_c), ptr(exner_km12_c), ptr(pstar_c), ptr(pk), ptr(p_km1), ptr(delpk), ptr(delpkm1), ptr(exk), ptr(exkm1), ptr(amdetk), ptr(ekm14), ptr(ekm34), ptr(kmin), ptr(bddi_c), ptr(recip_pstar_c));
    { const int _e17 = ndd;
    for (i = 1; i <= _e17; ++i) {
      if ((pk(i) > ((pstar_c(i) - 15000.0)))) bddi_c(i) = false;
    } }
    dd_init_6a(ndd, npossdd, n_wtrac, ptr(th_k_c), ptr(q_k_c), ptr(the_k_c), ptr(qe_k_c), ptr(qse_k_c), ptr(pk), ptr(exk), ptr(thdd_k), ptr(qdd_k), ptr(deltd), ptr(delqd), ptr(bdd_start_c), k, ptr(bddi_c), ptr(bdd_on_c), l_tracer, ntra, ptr(tra_k_c), ptr(trae_k_c), ptr(tradd_k), ptr(deltrad), nullptr);
    { const int _e18 = ndd;
    for (i = 1; i <= _e18; ++i) {
      if ((bdd_start_c(i) || bdd_on_c(i))) bdd_on_c(i) = true;
    } }
    if (flg_dwn_flx) {
      { const int _e19 = ndd;
      for (i = 1; i <= _e19; ++i) {
        if (bdd_start_c(i)) dd_flux(index1(i), k) = flx_dd_k(index1(i));
      } }
    }
    nddon_tmp = 0;
    { const int _e20 = ndd;
    for (i = 1; i <= _e20; ++i) {
      if (bdd_on_c(i)) {
        nddon_tmp = (nddon_tmp + 1);
      }
    } }
    downd_6a(ndd, npossdd, k, klev, ntra, n_wtrac, nddon_tmp, ptr(iccb_c), l_tracer, ptr(bwater_k_c), timestep, ptr(the_k_c), ptr(the_km1_c), ptr(qe_k_c), ptr(qe_km1_c), ptr(qse_km1_c), ptr(p_km1), ptr(delpk), ptr(delpkm1), ptr(exk), ptr(exkm1), ptr(deltd), ptr(delqd), ptr(amdetk), ptr(ekm14), ptr(ekm34), ptr(flx_ud_k_c), ptr(cca_c), ptr(trae_k_c), ptr(trae_km1_c), ptr(deltrad), ptr(bdd_start_c), ptr(bddwt_k_c), ptr(bddwt_km1_c), ptr(bdd_on_c), ptr(thdd_k), ptr(qdd_k), ptr(dthbydt_k_c), ptr(dthbydt_km1_c), ptr(dqbydt_k_c), ptr(dqbydt_km1_c), ptr(rain_c), ptr(snow_c), ptr(precip_k_c), ptr(rain_env), ptr(snow_env), ptr(rain_dd), ptr(snow_dd), ptr(flx_dd_k_c), ptr(tradd_k), ptr(dtra_k_c), ptr(dtra_km1_c), nullptr, nullptr);
    { const int _e21 = ndd;
    for (i = 1; i <= _e21; ++i) {
      dt_dd(index1(i), k) = (dt_dd(index1(i), k) + (((dthbydt_k_c(i) - dthbydt(index1(i), k))) * exner_layer_centres(index1(i), k)));
      dt_dd(index1(i), (k - 1)) = (dt_dd(index1(i), (k - 1)) + (((dthbydt_km1_c(i) - dthbydt(index1(i), (k - 1)))) * exner_layer_centres(index1(i), (k - 1))));
      dq_dd(index1(i), k) = (dq_dd(index1(i), k) + ((dqbydt_k_c(i) - dqbydt(index1(i), k))));
      dq_dd(index1(i), (k - 1)) = (dq_dd(index1(i), (k - 1)) + ((dqbydt_km1_c(i) - dqbydt(index1(i), (k - 1)))));
      dthbydt(index1(i), k) = dthbydt_k_c(i);
      dthbydt(index1(i), (k - 1)) = dthbydt_km1_c(i);
      dqbydt(index1(i), k) = dqbydt_k_c(i);
      dqbydt(index1(i), (k - 1)) = dqbydt_km1_c(i);
    } }
    if (flg_dwn_flx) {
      { const int _e22 = ndd;
      for (i = 1; i <= _e22; ++i) {
        if (bdd_on_c(i)) {
          dd_flux(index1(i), (k - 1)) = flx_dd_k_c(i);
        }
      } }
    }
    if (flg_entr_dwn) {
      { const int _e23 = ndd;
      for (i = 1; i <= _e23; ++i) {
        if (bdd_on_c(i)) {
          entrain_dwn(index1(i), k) = ((((1.0 - amdetk(i))) * ((ekm14(i) + (ekm34(i) * ((1.0 + ekm14(i))))))) * dd_flux(index1(i), k));
        }
      } }
    }
    if (flg_detr_dwn) {
      { const int _e24 = ndd;
      for (i = 1; i <= _e24; ++i) {
        if (bdd_on_c(i)) {
          detrain_dwn(index1(i), k) = (-(amdetk(i) * dd_flux(index1(i), k)));
        }
      } }
    }
    if ((k == 2)) {
      { const int _e25 = ndd;
      for (i = 1; i <= _e25; ++i) {
        rain(index1(i)) = rain_c(i);
        snow(index1(i)) = snow_c(i);
      } }
    }
    { const int _e26 = ndd;
    for (i = 1; i <= _e26; ++i) {
      precip(index1(i), k) = precip_k_c(i);
      rain_3d(index1(i), (k - 1)) = ((rain_3d(index1(i), (k - 1)) + rain_dd(i)) + rain_env(i));
      snow_3d(index1(i), (k - 1)) = ((snow_3d(index1(i), (k - 1)) + snow_dd(i)) + snow_env(i));
    } }
    if (l_tracer) {
      { const int _e27 = ntra;
      for (ktra = 1; ktra <= _e27; ++ktra) {
        { const int _e28 = ndd;
        for (i = 1; i <= _e28; ++i) {
          dtrabydt(index1(i), k, ktra) = dtra_k_c(i, ktra);
          dtrabydt(index1(i), (k - 1), ktra) = dtra_km1_c(i, ktra);
        } }
      } }
    }
    if (l_wtrac_conv) {
      { const int _e29 = n_wtrac;
      for (i_wt = 1; i_wt <= _e29; ++i_wt) {
        { const int _e30 = ndd;
        for (i = 1; i <= _e30; ++i) {
          /* F2C-UNSUPPORTED (line 650): call of non-name */
          throw std::runtime_error("dd_all_call_6a: line 650 not ported (call of non-name)");
          /* F2C-UNSUPPORTED (line 651): call of non-name */
          throw std::runtime_error("dd_all_call_6a: line 651 not ported (call of non-name)");
          /* F2C-UNSUPPORTED (line 652): call of non-name */
          throw std::runtime_error("dd_all_call_6a: line 652 not ported (call of non-name)");
          if ((k == 2)) {
            /* F2C-UNSUPPORTED (line 654): call of non-name */
            throw std::runtime_error("dd_all_call_6a: line 654 not ported (call of non-name)");
            /* F2C-UNSUPPORTED (line 655): call of non-name */
            throw std::runtime_error("dd_all_call_6a: line 655 not ported (call of non-name)");
          }
        } }
      } }
    }
  } }
  if (l_wtrac_conv) {
    if (wtrac_conv_mod::l_wtrac_conv) throw std::runtime_error("dd_all_call_6a: water tracers not ported");
    if (wtrac_conv_mod::l_wtrac_conv) throw std::runtime_error("dd_all_call_6a: water tracers not ported");
  }
  return;
}

}  // namespace lfric::physics
