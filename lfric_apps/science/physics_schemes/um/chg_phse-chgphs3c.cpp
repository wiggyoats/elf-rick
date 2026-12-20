// chg_phse-chgphs3c (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/chg_phse-chgphs3c.hpp"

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

// chg_phse (chg_phse-chgphs3c.f90 lines 29-283)
void chg_phse(int npnts, double* rain_p, double* snow_p, double* dthbydt_km1_p, double* exk_p, double* exkm1_p, double* delpkm1_p, double* the_k_p, double* the_km1_p, double timestep, double* cca_p, void* wtrac_conv_old_p) {
  using cv_run_mod::t_melt_snow;
  using cv_run_mod::pr_melt_frz_opt;
  using cv_param_mod::precip_area_fac;
  using cv_param_mod::t_frez_rain;
  using cv_param_mod::pr_melt_tdep;
  using cv_param_mod::pr_melt_frz_tdep;
  using planet_constants_mod::g;
  using planet_constants_mod::cp;
  using water_constants_mod::lf;
  using water_constants_mod::tm;
  using wtrac_conv_mod::l_wtrac_conv;
  V1<double> rain{rain_p, 1};
  V1<double> snow{snow_p, 1};
  V1<double> dthbydt_km1{dthbydt_km1_p, 1};
  V1<double> exk{exk_p, 1};
  V1<double> exkm1{exkm1_p, 1};
  V1<double> delpkm1{delpkm1_p, 1};
  V1<double> the_k{the_k_p, 1};
  V1<double> the_km1{the_km1_p, 1};
  V1<double> cca{cca_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "CHG_PHSE";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] lg bppnwt_k = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg bppnwt_km1 = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] double factor = uninit_value<double>();
  [[maybe_unused]] double precip_limit = uninit_value<double>();
  [[maybe_unused]] double precip_area = uninit_value<double>();
  [[maybe_unused]] double the_km1_new = uninit_value<double>();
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
      the_km1_new = (the_km1(i) + (timestep * dthbydt_km1(i)));
      bppnwt_km1 = (the_km1_new > (tm / exkm1(i)));
      factor = ((lf * g) / (((exkm1(i) * cp) * delpkm1(i))));
      precip_area = (precip_area_fac * cca(i));
      if ((bppnwt_km1 && ((snow(i) > 0.0)))) {
        if (((3.0 * melt_tscale) > (((the_km1_new * exkm1(i)) - tm)))) {
          precip_melt(i) = (((snow(i) * (((the_km1_new * exkm1(i)) - tm))) * (((the_km1_new * exkm1(i)) - (the_k(i) * exk(i))))) * r_melt_tscale2);
        } else {
          precip_melt(i) = snow(i);
        }
        precip_melt(i) = fmax2(0.0, precip_melt(i));
        precip_limit = ((precip_area * ((the_km1_new - (tm / exkm1(i))))) / ((timestep * factor)));
        precip_melt(i) = fmin2(precip_limit, precip_melt(i));
        precip_melt(i) = fmin2(snow(i), precip_melt(i));
        dthbydt_km1(i) = (dthbydt_km1(i) - (precip_melt(i) * factor));
        rain(i) = (rain(i) + precip_melt(i));
        snow(i) = (snow(i) - precip_melt(i));
      }
      if (((pr_melt_frz_opt == pr_melt_frz_tdep) && (((!bppnwt_km1) && ((rain(i) > 0.0)))))) {
        precip_frez(i) = (((rain(i) * ((tm - (the_km1_new * exkm1(i))))) * (((the_km1_new * exkm1(i)) - (the_k(i) * exk(i))))) * r_frez_tscale2);
        precip_frez(i) = fmax2(0.0, precip_frez(i));
        precip_limit = ((precip_area * (((tm / exkm1(i)) - the_km1_new))) / ((timestep * factor)));
        precip_frez(i) = fmin2(precip_limit, precip_frez(i));
        precip_frez(i) = fmin2(rain(i), precip_frez(i));
        dthbydt_km1(i) = (dthbydt_km1(i) + (precip_frez(i) * factor));
        rain(i) = (rain(i) - precip_frez(i));
        snow(i) = (snow(i) + precip_frez(i));
      }
    } }
  } else {
    { const int _e2 = npnts;
    for (i = 1; i <= _e2; ++i) {
      precip_melt(i) = 0.0;
      precip_frez(i) = 0.0;
      the_km1_new = (the_km1(i) + (timestep * dthbydt_km1(i)));
      bppnwt_k = (the_k(i) > (tm / exk(i)));
      bppnwt_km1 = (the_km1_new > (tm / exkm1(i)));
      factor = ((lf * g) / (((exkm1(i) * cp) * delpkm1(i))));
      precip_area = (precip_area_fac * cca(i));
      if ((!bppnwt_km1 && ((bppnwt_k || (rain(i) > 0.0))))) {
        precip_frez(i) = fmin2(rain(i), (((precip_area * (((tm / exkm1(i)) - the_km1_new))) / ((timestep * factor)))));
        dthbydt_km1(i) = (dthbydt_km1(i) + (precip_frez(i) * factor));
        snow(i) = (snow(i) + precip_frez(i));
        rain(i) = (rain(i) - precip_frez(i));
      }
      if ((bppnwt_km1 && ((!bppnwt_k || (snow(i) > 0.0))))) {
        precip_melt(i) = fmin2(snow(i), (((precip_area * ((the_km1_new - (tm / exkm1(i))))) / ((timestep * factor)))));
        dthbydt_km1(i) = (dthbydt_km1(i) - (precip_melt(i) * factor));
        rain(i) = (rain(i) + precip_melt(i));
        snow(i) = (snow(i) - precip_melt(i));
      }
    } }
  }
  if (l_wtrac_conv) {
    throw std::runtime_error("chg_phse: lines 275-277 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics
