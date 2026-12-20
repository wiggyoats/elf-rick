// crs_frzl-crsfrz3c (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/crs_frzl-crsfrz3c.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/fortran.hpp"
#include "support/farray.hpp"
#include "support/f2c_rt.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/cv_run_mod.hpp"
#include "science/physics_schemes/um/modules/cv_param_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"
#include "science/physics_schemes/um/modules/wtrac_conv_mod.hpp"

namespace lfric::physics {

// crs_frzl (crs_frzl-crsfrz3c.f90 lines 29-253)
void crs_frzl(int npnts, lg* bddwt_km1_p, double* exk_p, double* exkm1_p, double* flx_dd_km1_p, double* thdd_k_p, double* thdd_km1_p, double* rain_p, double* snow_p, void* wtrac_conv_old_p) {
  using cv_run_mod::t_melt_snow;
  using cv_run_mod::pr_melt_frz_opt;
  using cv_param_mod::t_frez_rain;
  using cv_param_mod::pr_melt_tdep;
  using cv_param_mod::pr_melt_frz_tdep;
  using planet_constants_mod::g;
  using planet_constants_mod::cp;
  using water_constants_mod::lf;
  using water_constants_mod::tm;
  using wtrac_conv_mod::l_wtrac_conv;
  V1<lg> bddwt_km1{bddwt_km1_p, 1};
  V1<double> exk{exk_p, 1};
  V1<double> exkm1{exkm1_p, 1};
  V1<double> flx_dd_km1{flx_dd_km1_p, 1};
  V1<double> thdd_k{thdd_k_p, 1};
  V1<double> thdd_km1{thdd_km1_p, 1};
  V1<double> rain{rain_p, 1};
  V1<double> snow{snow_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "CRS_FRZL";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] double factor = uninit_value<double>();
  [[maybe_unused]] double precip_limit = uninit_value<double>();
  [[maybe_unused]] A1<double> precip_frez(1, npnts);
  [[maybe_unused]] A1<double> precip_melt(1, npnts);
  [[maybe_unused]] double melt_tscale = uninit_value<double>();
  [[maybe_unused]] double r_melt_tscale2 = uninit_value<double>();
  [[maybe_unused]] double frez_tscale = uninit_value<double>();
  [[maybe_unused]] double r_frez_tscale2 = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if (((pr_melt_frz_opt == pr_melt_tdep) || (pr_melt_frz_opt == pr_melt_frz_tdep))) {
    melt_tscale = (t_melt_snow - tm);
    r_melt_tscale2 = (1.0 / fipow(melt_tscale, 2));
    frez_tscale = (t_frez_rain - tm);
    r_frez_tscale2 = (1.0 / fipow(frez_tscale, 2));
    { const int _e1 = npnts;
    for (i = 1; i <= _e1; ++i) {
      precip_melt(i) = 0.0;
      precip_frez(i) = 0.0;
      factor = ((((exkm1(i) * cp) * flx_dd_km1(i))) / ((lf * g)));
      if (((((thdd_km1(i) * exkm1(i)) > tm)) && ((snow(i) > 0.0)))) {
        if (((3.0 * melt_tscale) > (((thdd_km1(i) * exkm1(i)) - tm)))) {
          precip_melt(i) = (((snow(i) * (((thdd_km1(i) * exkm1(i)) - tm))) * (((thdd_km1(i) * exkm1(i)) - (thdd_k(i) * exk(i))))) * r_melt_tscale2);
        } else {
          precip_melt(i) = snow(i);
        }
        precip_melt(i) = fmax2(0.0, precip_melt(i));
        precip_limit = (((thdd_km1(i) - (tm / exkm1(i)))) * factor);
        precip_melt(i) = fmin2(precip_limit, precip_melt(i));
        precip_melt(i) = fmin2(snow(i), precip_melt(i));
        thdd_km1(i) = (thdd_km1(i) - (precip_melt(i) / factor));
        rain(i) = (rain(i) + precip_melt(i));
        snow(i) = (snow(i) - precip_melt(i));
      }
      if ((((pr_melt_frz_opt == pr_melt_frz_tdep) && (((thdd_km1(i) * exkm1(i)) < tm))) && ((rain(i) > 0.0)))) {
        precip_frez(i) = (((rain(i) * ((tm - (thdd_km1(i) * exkm1(i))))) * (((thdd_km1(i) * exkm1(i)) - (thdd_k(i) * exk(i))))) * r_frez_tscale2);
        precip_frez(i) = fmax2(0.0, precip_frez(i));
        precip_limit = ((((tm / exkm1(i)) - thdd_km1(i))) * factor);
        precip_frez(i) = fmin2(precip_limit, precip_frez(i));
        precip_frez(i) = fmin2(rain(i), precip_frez(i));
        thdd_km1(i) = (thdd_km1(i) + (precip_frez(i) / factor));
        rain(i) = (rain(i) - precip_frez(i));
        snow(i) = (snow(i) + precip_frez(i));
      }
    } }
  } else {
    { const int _e2 = npnts;
    for (i = 1; i <= _e2; ++i) {
      precip_melt(i) = 0.0;
      precip_frez(i) = 0.0;
      factor = ((((exkm1(i) * cp) * flx_dd_km1(i))) / ((lf * g)));
      if (((!bddwt_km1(i) && (rain(i) > 0.0)) && (((thdd_km1(i) * exkm1(i)) < tm)))) {
        precip_frez(i) = ((((tm / exkm1(i)) - thdd_km1(i))) * factor);
        precip_frez(i) = fmin2(rain(i), precip_frez(i));
        thdd_km1(i) = (thdd_km1(i) + (precip_frez(i) / factor));
        rain(i) = (rain(i) - precip_frez(i));
        snow(i) = (snow(i) + precip_frez(i));
      } else if ((bddwt_km1(i) && (snow(i) > 0.0))) {
        precip_melt(i) = (((thdd_km1(i) - (tm / exkm1(i)))) * factor);
        precip_melt(i) = fmin2(snow(i), precip_melt(i));
        thdd_km1(i) = (thdd_km1(i) - (precip_melt(i) / factor));
        rain(i) = (rain(i) + precip_melt(i));
        snow(i) = (snow(i) - precip_melt(i));
      }
    } }
  }
  if (l_wtrac_conv) {
    throw std::runtime_error("crs_frzl: lines 245-247 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics
