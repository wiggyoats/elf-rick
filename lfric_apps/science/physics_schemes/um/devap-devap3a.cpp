// devap-devap3a (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/devap-devap3a.hpp"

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
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"
#include "science/physics_schemes/um/evp-evp3a.hpp"

namespace lfric::physics {

// devap (devap-devap3a.f90 lines 44-250)
void devap(int npnts, lg* bddwt_km1_p, double* thdd_k_p, double* thdds_p, double* qdds_p, double* flx_dd_km1_p, double* exk_p, double* exkm1_p, double* qsatdd_p, double* delpkm1_p, double* cca_p, double* pkm1_p, double* thdd_km1_p, double* qdd_km1_p, double* rain_p, double* snow_p) {
  using planet_constants_mod::g;
  using planet_constants_mod::cp;
  using planet_constants_mod::r;
  using cv_param_mod::dd_area_fac;
  using water_constants_mod::lc;
  using water_constants_mod::lf;
  V1<lg> bddwt_km1{bddwt_km1_p, 1};
  V1<double> thdd_k{thdd_k_p, 1};
  V1<double> thdds{thdds_p, 1};
  V1<double> qdds{qdds_p, 1};
  V1<double> flx_dd_km1{flx_dd_km1_p, 1};
  V1<double> exk{exk_p, 1};
  V1<double> exkm1{exkm1_p, 1};
  V1<double> qsatdd{qsatdd_p, 1};
  V1<double> delpkm1{delpkm1_p, 1};
  V1<double> cca{cca_p, 1};
  V1<double> pkm1{pkm1_p, 1};
  V1<double> thdd_km1{thdd_km1_p, 1};
  V1<double> qdd_km1{qdd_km1_p, 1};
  V1<double> rain{rain_p, 1};
  V1<double> snow{snow_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "DEVAP";
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] A1<lg> bevap(1, npnts);
  [[maybe_unused]] A1<lg> bsat(1, npnts);
  [[maybe_unused]] lg l_rates_adjusted = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] A1<lg> full_evap_rain(1, npnts);
  [[maybe_unused]] A1<lg> full_evap_snow(1, npnts);
  [[maybe_unused]] A1<double> tevp(1, npnts);
  [[maybe_unused]] A1<double> evap_rain(1, npnts);
  [[maybe_unused]] A1<double> sub_snow(1, npnts);
  [[maybe_unused]] A1<double> delq(1, npnts);
  [[maybe_unused]] A1<double> delth(1, npnts);
  [[maybe_unused]] double delqe = uninit_value<double>();
  [[maybe_unused]] double delths = uninit_value<double>();
  [[maybe_unused]] double factor = uninit_value<double>();
  [[maybe_unused]] double pincr = uninit_value<double>();
  [[maybe_unused]] A1<double> rho(1, npnts);
  { const int _e1 = npnts;
  for (i = 1; i <= _e1; ++i) {
    delq(i) = (qsatdd(i) - qdd_km1(i));
    bevap(i) = (((((rain(i) > 0.0)) || ((snow(i) > 0.0)))) && ((delq(i) > 0.0)));
    bsat(i) = (delq(i) < 0.0);
    if (bevap(i)) {
      tevp(i) = (((((thdd_k(i) * exk(i))) + ((thdd_km1(i) * exkm1(i))))) * 0.5);
      rho(i) = (pkm1(i) / ((r * tevp(i))));
    }
  } }
  evp(npnts, 1, ptr(bevap), dd_area_fac, ptr(rain), ptr(tevp), ptr(cca), ptr(rho), ptr(delq), ptr(delpkm1), ptr(pkm1), ptr(evap_rain), ptr(full_evap_rain));
  evp(npnts, 2, ptr(bevap), dd_area_fac, ptr(snow), ptr(tevp), ptr(cca), ptr(rho), ptr(delq), ptr(delpkm1), ptr(pkm1), ptr(sub_snow), ptr(full_evap_snow));
  { const int _e2 = npnts;
  for (i = 1; i <= _e2; ++i) {
    if (bevap(i)) {
      evap_rain(i) = ((evap_rain(i) * cca(i)) * dd_area_fac);
      sub_snow(i) = ((sub_snow(i) * cca(i)) * dd_area_fac);
      delth(i) = (-((((((lc * evap_rain(i))) + ((((lc + lf)) * sub_snow(i))))) * g) / (((cp * exkm1(i)) * flx_dd_km1(i)))));
      delqe = ((((evap_rain(i) + sub_snow(i))) * g) / flx_dd_km1(i));
      delths = (thdds(i) - thdd_km1(i));
      l_rates_adjusted = false;
      if ((delth(i) < delths)) {
        l_rates_adjusted = true;
        factor = (delths / delth(i));
        delth(i) = delths;
        delqe = (delqe * factor);
        evap_rain(i) = (evap_rain(i) * factor);
        sub_snow(i) = (sub_snow(i) * factor);
      }
      rain(i) = (rain(i) - evap_rain(i));
      if ((rain(i) < 0.0)) rain(i) = 0.0;
      snow(i) = (snow(i) - sub_snow(i));
      if ((snow(i) < 0.0)) snow(i) = 0.0;
      thdd_km1(i) = (thdd_km1(i) + delth(i));
      qdd_km1(i) = (qdd_km1(i) + delqe);
      if ((!l_rates_adjusted)) {
        if (full_evap_rain(i)) rain(i) = 0.0;
        if (full_evap_snow(i)) snow(i) = 0.0;
      }
    } else if (bsat(i)) {
      pincr = (((qdd_km1(i) - qdds(i)) * flx_dd_km1(i)) / g);
      qdd_km1(i) = qdds(i);
      thdd_km1(i) = thdds(i);
      if (bddwt_km1(i)) {
        rain(i) = (rain(i) + pincr);
      } else {
        snow(i) = (snow(i) + pincr);
      }
    }
  } }
  return;
}

}  // namespace lfric::physics
