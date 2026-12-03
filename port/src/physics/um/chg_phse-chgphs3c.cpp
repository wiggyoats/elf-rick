// chg_phse-chgphs3c (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "physics/um/chg_phse-chgphs3c.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/fortran.hpp"
#include "physics/um/farray.hpp"
#include "physics/um/f2c_rt.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/um/modules/cv_run_mod.hpp"
#include "physics/um/modules/cv_param_mod.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"
#include "physics/um/modules/water_constants_mod.hpp"
#include "physics/um/modules/wtrac_conv_mod.hpp"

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
        throw std::runtime_error("chg_phse: lines 175-201 not ported (not run in the BOMEX reference)");
      }
      if (((pr_melt_frz_opt == pr_melt_frz_tdep) && (((!bppnwt_km1) && ((rain(i) > 0.0)))))) {
        throw std::runtime_error("chg_phse: lines 208-227 not ported (not run in the BOMEX reference)");
      }
    } }
  } else {
    throw std::runtime_error("chg_phse: lines 236-267 not ported (not run in the BOMEX reference)");
  }
  if (l_wtrac_conv) {
    throw std::runtime_error("chg_phse: lines 275-277 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics
