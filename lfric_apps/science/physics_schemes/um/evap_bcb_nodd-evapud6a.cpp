// evap_bcb_nodd-evapud6a (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/evap_bcb_nodd-evapud6a.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/fortran.hpp"
#include "support/farray.hpp"
#include "support/f2c_rt.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/wtrac_conv_mod.hpp"
#include "science/physics_schemes/um/chg_phse-chgphs3c.hpp"
#include "science/physics_schemes/um/pevp_bcb-5a.hpp"

namespace lfric::physics {

// evap_bcb_nodd_6a (evap_bcb_nodd-evapud6a.f90 lines 33-363)
void evap_bcb_nodd_6a(int npnts, int n_nodd, int n_wtrac, int kct, int* iccb_p, int* index1_p, lg* bwater_p, double timestep, double* p_layer_centres_p, double* p_layer_boundaries_p, double* exner_layer_centres_p, double* the_p, double* qe_p, double* qse_p, double* cca_p, double* precip_p, double* dthbydt_p, double* dqbydt_p, double* rain_p, double* snow_p, double* rain_3d_p, double* snow_3d_p, double* dt_dd_p, double* dq_dd_p, void* wtrac_p_p, void* wtrac_e_p) {
  using wtrac_conv_mod::l_wtrac_conv;
  V1<int> iccb{iccb_p, 1};
  V1<int> index1{index1_p, 1};
  V2<lg> bwater{bwater_p, 1, (npnts), 2};
  V2<double> p_layer_centres{p_layer_centres_p, 1, (npnts), 0};
  V2<double> p_layer_boundaries{p_layer_boundaries_p, 1, (npnts), 0};
  V2<double> exner_layer_centres{exner_layer_centres_p, 1, (npnts), 0};
  V2<double> the{the_p, 1, (npnts), 1};
  V2<double> qe{qe_p, 1, (npnts), 1};
  V2<double> qse{qse_p, 1, (npnts), 1};
  V1<double> cca{cca_p, 1};
  V2<double> precip{precip_p, 1, (npnts), 1};
  V2<double> dthbydt{dthbydt_p, 1, (npnts), 1};
  V2<double> dqbydt{dqbydt_p, 1, (npnts), 1};
  V1<double> rain{rain_p, 1};
  V1<double> snow{snow_p, 1};
  V2<double> rain_3d{rain_3d_p, 1, (npnts), 1};
  V2<double> snow_3d{snow_3d_p, 1, (npnts), 1};
  V2<double> dt_dd{dt_dd_p, 1, (npnts), 1};
  V2<double> dq_dd{dq_dd_p, 1, (npnts), 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "EVAP_BCB_NODD_6A";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int i_wt = uninit_value<int>();
  [[maybe_unused]] A1<int> iccb_c(1, n_nodd);
  [[maybe_unused]] A1<double> pkm1_c(1, n_nodd);
  [[maybe_unused]] A1<double> exk_c(1, n_nodd);
  [[maybe_unused]] A1<double> exkm1_c(1, n_nodd);
  [[maybe_unused]] A1<double> delpkm1_c(1, n_nodd);
  [[maybe_unused]] A1<double> the_k_c(1, n_nodd);
  [[maybe_unused]] A1<double> qe_km1_c(1, n_nodd);
  [[maybe_unused]] A1<double> qse_km1_c(1, n_nodd);
  [[maybe_unused]] A1<double> the_km1_c(1, n_nodd);
  [[maybe_unused]] A1<double> dthbydt_km1_c(1, n_nodd);
  [[maybe_unused]] A1<double> dqbydt_km1_c(1, n_nodd);
  [[maybe_unused]] A1<double> rain_c(1, n_nodd);
  [[maybe_unused]] A1<double> snow_c(1, n_nodd);
  [[maybe_unused]] A1<double> cca_c(1, n_nodd);
  [[maybe_unused]] A2<double> qe_km1_c_wtrac;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if (l_wtrac_conv) {
    throw std::runtime_error("evap_bcb_nodd_6a: lines 186-187 not ported (not run in the BOMEX reference)");
  }
  { const int _e1 = 2; const int _s2 = (-1);
  for (k = (kct + 1); _s2 > 0 ? k <= _e1 : k >= _e1; k += _s2) {
    { const int _e3 = n_nodd;
    for (i = 1; i <= _e3; ++i) {
      the_k_c(i) = the(index1(i), k);
      the_km1_c(i) = the(index1(i), (k - 1));
      qe_km1_c(i) = qe(index1(i), (k - 1));
      qse_km1_c(i) = qse(index1(i), (k - 1));
      dthbydt_km1_c(i) = dthbydt(index1(i), (k - 1));
      dqbydt_km1_c(i) = dqbydt(index1(i), (k - 1));
    } }
    if ((k == (kct + 1))) {
      { const int _e4 = n_nodd;
      for (i = 1; i <= _e4; ++i) {
        rain_c(i) = 0.0;
        snow_c(i) = 0.0;
        iccb_c(i) = iccb(index1(i));
        cca_c(i) = cca(index1(i));
      } }
    }
    if ((k == (kct + 1))) {
      { const int _e5 = n_nodd;
      for (i = 1; i <= _e5; ++i) {
        exk_c(i) = exner_layer_centres(index1(i), k);
      } }
    } else {
      { const int _e6 = n_nodd;
      for (i = 1; i <= _e6; ++i) {
        exk_c(i) = exkm1_c(i);
      } }
    }
    { const int _e7 = n_nodd;
    for (i = 1; i <= _e7; ++i) {
      pkm1_c(i) = p_layer_centres(index1(i), (k - 1));
      delpkm1_c(i) = (p_layer_boundaries(index1(i), (k - 2)) - p_layer_boundaries(index1(i), (k - 1)));
      exkm1_c(i) = exner_layer_centres(index1(i), (k - 1));
    } }
    if (l_wtrac_conv) {
      throw std::runtime_error("evap_bcb_nodd_6a: lines 228-241 not ported (not run in the BOMEX reference)");
    }
    { const int _e8 = n_nodd;
    for (i = 1; i <= _e8; ++i) {
      if (bwater(index1(i), k)) {
        rain_c(i) = (rain_c(i) + precip(index1(i), k));
      } else {
        snow_c(i) = (snow_c(i) + precip(index1(i), k));
      }
    } }
    if (l_wtrac_conv) {
      throw std::runtime_error("evap_bcb_nodd_6a: lines 253-263 not ported (not run in the BOMEX reference)");
    }
    if (l_wtrac_conv) {
      throw std::runtime_error("evap_bcb_nodd_6a: lines 273-274 not ported (not run in the BOMEX reference)");
    }
    chg_phse(n_nodd, ptr(rain_c), ptr(snow_c), ptr(dthbydt_km1_c), ptr(exk_c), ptr(exkm1_c), ptr(delpkm1_c), ptr(the_k_c), ptr(the_km1_c), timestep, ptr(cca_c), nullptr);
    if (l_wtrac_conv) {
      throw std::runtime_error("evap_bcb_nodd_6a: lines 283-284 not ported (not run in the BOMEX reference)");
    }
    pevp_bcb(n_nodd, (k - 1), ptr(iccb_c), ptr(the_km1_c), ptr(pkm1_c), ptr(qe_km1_c), ptr(qse_km1_c), ptr(delpkm1_c), ptr(rain_c), ptr(snow_c), ptr(dthbydt_km1_c), ptr(dqbydt_km1_c), ptr(exkm1_c), timestep, ptr(cca_c));
    if (l_wtrac_conv) {
      throw std::runtime_error("evap_bcb_nodd_6a: lines 298-301 not ported (not run in the BOMEX reference)");
    }
    { const int _e9 = n_nodd;
    for (i = 1; i <= _e9; ++i) {
      dt_dd(index1(i), (k - 1)) = (dt_dd(index1(i), (k - 1)) + (((dthbydt_km1_c(i) - dthbydt(index1(i), (k - 1)))) * exner_layer_centres(index1(i), (k - 1))));
      dq_dd(index1(i), (k - 1)) = (dq_dd(index1(i), (k - 1)) + ((dqbydt_km1_c(i) - dqbydt(index1(i), (k - 1)))));
      dthbydt(index1(i), (k - 1)) = dthbydt_km1_c(i);
      dqbydt(index1(i), (k - 1)) = dqbydt_km1_c(i);
      precip(index1(i), k) = 0.0;
    } }
    if (l_wtrac_conv) {
      throw std::runtime_error("evap_bcb_nodd_6a: lines 318-323 not ported (not run in the BOMEX reference)");
    }
    if ((k == 2)) {
      { const int _e10 = n_nodd;
      for (i = 1; i <= _e10; ++i) {
        rain(index1(i)) = (rain(index1(i)) + rain_c(i));
        snow(index1(i)) = (snow(index1(i)) + snow_c(i));
      } }
    }
    if (l_wtrac_conv) {
      throw std::runtime_error("evap_bcb_nodd_6a: lines 334-343 not ported (not run in the BOMEX reference)");
    }
    { const int _e11 = n_nodd;
    for (i = 1; i <= _e11; ++i) {
      rain_3d(index1(i), (k - 1)) = (rain_3d(index1(i), (k - 1)) + rain_c(i));
      snow_3d(index1(i), (k - 1)) = (snow_3d(index1(i), (k - 1)) + snow_c(i));
    } }
  } }
  if (l_wtrac_conv) {
    throw std::runtime_error("evap_bcb_nodd_6a: lines 355-356 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics
