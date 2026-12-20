// pevp_bcb-5a (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/pevp_bcb-5a.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/fortran.hpp"
#include "support/farray.hpp"
#include "support/f2c_rt.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/cv_param_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"
#include "science/physics_schemes/um/evp-evp3a.hpp"
#include "science/physics_schemes/um/satcal-5a.hpp"

namespace lfric::physics {

// pevp_bcb (pevp_bcb-5a.f90 lines 29-229)
void pevp_bcb(int npnts, int k, int* iccb_p, double* th_p, double* pk_p, double* q_p, double* qse_p, double* delp_p, double* rain_p, double* snow_p, double* dthbydt_p, double* dqbydt_p, double* exk_p, double timestep, double* cca_p) {
  using cv_param_mod::precip_area_fac;
  using planet_constants_mod::g;
  using planet_constants_mod::r;
  using planet_constants_mod::cp;
  using water_constants_mod::lc;
  using water_constants_mod::lf;
  V1<int> iccb{iccb_p, 1};
  V1<double> th{th_p, 1};
  V1<double> pk{pk_p, 1};
  V1<double> q{q_p, 1};
  V1<double> qse{qse_p, 1};
  V1<double> delp{delp_p, 1};
  V1<double> rain{rain_p, 1};
  V1<double> snow{snow_p, 1};
  V1<double> dthbydt{dthbydt_p, 1};
  V1<double> dqbydt{dqbydt_p, 1};
  V1<double> exk{exk_p, 1};
  V1<double> cca{cca_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "PEVP_BCB";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] A1<lg> bevap(1, npnts);
  [[maybe_unused]] lg l_rates_adjusted = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] A1<lg> full_evap_rain(1, npnts);
  [[maybe_unused]] A1<lg> full_evap_snow(1, npnts);
  [[maybe_unused]] A1<double> t(1, npnts);
  [[maybe_unused]] A1<double> evap_rain(1, npnts);
  [[maybe_unused]] A1<double> sub_snow(1, npnts);
  [[maybe_unused]] A1<double> delq(1, npnts);
  [[maybe_unused]] A1<double> ths(1, npnts);
  [[maybe_unused]] A1<double> qs(1, npnts);
  [[maybe_unused]] double dthbydt_evp = uninit_value<double>();
  [[maybe_unused]] double dqbydt_evp = uninit_value<double>();
  [[maybe_unused]] double dthbydt_sat = uninit_value<double>();
  [[maybe_unused]] double factor = uninit_value<double>();
  [[maybe_unused]] A1<double> rho(1, npnts);
  [[maybe_unused]] double precip_area = uninit_value<double>();
  [[maybe_unused]] double rtimestep = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = npnts;
  for (i = 1; i <= _e1; ++i) {
    t(i) = (th(i) * exk(i));
    bevap(i) = false;
    if ((k < iccb(i))) {
      delq(i) = (qse(i) - q(i));
      if (((((rain(i) > 0.0) || (snow(i) > 0.0))) && (delq(i) > 0.0))) {
        bevap(i) = true;
        rho(i) = (pk(i) / ((r * t(i))));
      }
    }
  } }
  evp(npnts, 1, ptr(bevap), precip_area_fac, ptr(rain), ptr(t), ptr(cca), ptr(rho), ptr(delq), ptr(delp), ptr(pk), ptr(evap_rain), ptr(full_evap_rain));
  evp(npnts, 2, ptr(bevap), precip_area_fac, ptr(snow), ptr(t), ptr(cca), ptr(rho), ptr(delq), ptr(delp), ptr(pk), ptr(sub_snow), ptr(full_evap_snow));
  satcal(npnts, ptr(th), ptr(pk), ptr(exk), ptr(q), ptr(th), ptr(qse), ptr(qs), ptr(ths));
  rtimestep = (1.0 / timestep);
  { const int _e2 = npnts;
  for (i = 1; i <= _e2; ++i) {
    if (bevap(i)) {
      dthbydt_evp = (-((((((lc * evap_rain(i))) + ((((lc + lf)) * sub_snow(i))))) * g) / (((cp * exk(i)) * delp(i)))));
      dqbydt_evp = ((((evap_rain(i) + sub_snow(i))) * g) / delp(i));
      dthbydt_sat = (((ths(i) - th(i))) * rtimestep);
      l_rates_adjusted = false;
      if ((dthbydt_evp < dthbydt_sat)) {
        // Adjust evaporation and sublimation rates to give saturation
        l_rates_adjusted = true;
        factor = (dthbydt_sat / dthbydt_evp);
        dthbydt_evp = dthbydt_sat;
        dqbydt_evp = (dqbydt_evp * factor);
        evap_rain(i) = (evap_rain(i) * factor);
        sub_snow(i) = (sub_snow(i) * factor);
      }
      precip_area = (cca(i) * precip_area_fac);
      dthbydt(i) = (dthbydt(i) + (dthbydt_evp * precip_area));
      dqbydt(i) = (dqbydt(i) + (dqbydt_evp * precip_area));
      rain(i) = (rain(i) - (evap_rain(i) * precip_area));
      snow(i) = (snow(i) - (sub_snow(i) * precip_area));
      if ((!l_rates_adjusted)) {
        if (full_evap_rain(i)) rain(i) = 0.0;
        if (full_evap_snow(i)) snow(i) = 0.0;
      }
    }
  } }
  return;
}

}  // namespace lfric::physics
