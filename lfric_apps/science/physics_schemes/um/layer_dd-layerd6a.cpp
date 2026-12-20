// layer_dd-layerd6a (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/layer_dd-layerd6a.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/fortran.hpp"
#include "support/farray.hpp"
#include "support/f2c_rt.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/cv_param_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"

namespace lfric::physics {

// layer_dd_6a (layer_dd-layerd6a.f90 lines 29-238)
void layer_dd_6a(int npnts, int k, int kct, double* the_k_p, double* the_km1_p, double* flx_strt_p, double* p_layer_centres_p, double* p_layer_boundaries_p, double* exner_layer_centres_p, double* exner_km12_p, double* pstar_p, double* pk_p, double* pkm1_p, double* delpk_p, double* delpkm1_p, double* exk_p, double* exkm1_p, double* amdetk_p, double* ekm14_p, double* ekm34_p, int* kmin_p, lg* bddi_p, double* recip_pstar_p) {
  using cv_param_mod::ae2;
  using cv_param_mod::det_lyr;
  using water_constants_mod::tm;
  V1<double> the_k{the_k_p, 1};
  V1<double> the_km1{the_km1_p, 1};
  V1<double> flx_strt{flx_strt_p, 1};
  V2<double> p_layer_centres{p_layer_centres_p, 1, (npnts), 0};
  V2<double> p_layer_boundaries{p_layer_boundaries_p, 1, (npnts), 0};
  V2<double> exner_layer_centres{exner_layer_centres_p, 1, (npnts), 0};
  V1<double> exner_km12{exner_km12_p, 1};
  V1<double> pstar{pstar_p, 1};
  V1<double> pk{pk_p, 1};
  V1<double> pkm1{pkm1_p, 1};
  V1<double> delpk{delpk_p, 1};
  V1<double> delpkm1{delpkm1_p, 1};
  V1<double> exk{exk_p, 1};
  V1<double> exkm1{exkm1_p, 1};
  V1<double> amdetk{amdetk_p, 1};
  V1<double> ekm14{ekm14_p, 1};
  V1<double> ekm34{ekm34_p, 1};
  V1<int> kmin{kmin_p, 1};
  V1<lg> bddi{bddi_p, 1};
  V1<double> recip_pstar{recip_pstar_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "LAYER_DD_6A";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] double ttk = uninit_value<double>();
  [[maybe_unused]] double ttkm1 = uninit_value<double>();
  [[maybe_unused]] double thkm12 = uninit_value<double>();
  [[maybe_unused]] double ttkm12 = uninit_value<double>();
  [[maybe_unused]] double incr_fac = uninit_value<double>();
  [[maybe_unused]] double ddcoef2a = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if ((k == kct)) {
    { const int _e1 = npnts;
    for (i = 1; i <= _e1; ++i) {
      kmin(i) = (kct + 1);
      pk(i) = p_layer_centres(i, k);
      delpk(i) = (-((p_layer_boundaries(i, k) - p_layer_boundaries(i, (k - 1)))));
      exk(i) = exner_layer_centres(i, k);
    } }
  } else {
    { const int _e2 = npnts;
    for (i = 1; i <= _e2; ++i) {
      pk(i) = pkm1(i);
      delpk(i) = delpkm1(i);
      exk(i) = exkm1(i);
    } }
  }
  { const int _e3 = npnts;
  for (i = 1; i <= _e3; ++i) {
    pkm1(i) = p_layer_centres(i, (k - 1));
    delpkm1(i) = (-((p_layer_boundaries(i, (k - 1)) - p_layer_boundaries(i, (k - 2)))));
    exkm1(i) = exner_layer_centres(i, (k - 1));
  } }
  ddcoef2a = 2.0;
  { const int _e4 = npnts;
  for (i = 1; i <= _e4; ++i) {
    if ((kmin(i) == (kct + 1))) {
      ttk = (the_k(i) * exk(i));
      ttkm1 = (the_km1(i) * exkm1(i));
      thkm12 = (((the_km1(i) + the_k(i))) * 0.5);
      ttkm12 = (thkm12 * exner_km12(i));
      if (((ttkm12 >= tm) && (ttk < tm))) {
        kmin(i) = k;
      } else if (((ttkm1 >= tm) && (ttkm12 < tm))) {
        kmin(i) = (k - 1);
      }
    }
    if ((pk(i) < (pstar(i) - det_lyr))) {
      ekm14(i) = ((ae2 * ((p_layer_boundaries(i, (k - 1)) - pk(i)))) * recip_pstar(i));
      ekm34(i) = ((ae2 * ((pkm1(i) - p_layer_boundaries(i, (k - 1))))) * recip_pstar(i));
      amdetk(i) = (((ekm14(i) + ekm34(i))) * ((1.0 - (1.0 / ae2))));
    } else {
      ekm14(i) = 0.0;
      ekm34(i) = 0.0;
      amdetk(i) = (delpk(i) / ((pstar(i) - p_layer_boundaries(i, k))));
    }
    if ((bddi(i) && (pk(i) < (pstar(i) - det_lyr)))) {
      if ((k == kmin(i))) {
        double incr_fac = (((flx_strt(i) * cv_param_mod::ddcoef1)) * recip_pstar(i));
        if ((incr_fac > 6.0)) incr_fac = 6.0;
        ekm14(i) = (ekm14(i) * incr_fac);
        ekm34(i) = (ekm34(i) * incr_fac);
      } else {
        ekm14(i) = (ekm14(i) * ddcoef2a);
        ekm34(i) = (ekm34(i) * ddcoef2a);
        amdetk(i) = (amdetk(i) * ddcoef2a);
      }
    }
  } }
  return;
}

}  // namespace lfric::physics
