// microbe (JULES jules/science/surface/microbe_jls.f90).
#include "physics/jules/microbe.hpp"

#include <cmath>

#include "physics/fortran.hpp"
#include "physics/jules/modules/jules_soil_biogeochem_mod.hpp"
#include "physics/jules/modules/jules_soil_mod.hpp"

namespace lfric::physics {

void microbe(int land_pts, int dim_cs1, int dim_cslayer, bool l_q10, V3<double> cs, V2<double> sthu,
             V2<double> sthf, V2<double> v_sat, V2<double> v_crit, V2<double> v_wilt, V2<double> tsoil,
             V3<double> resp_s, V1<double> veg_frac, V1<bool> l_soil_point) {
  using namespace jules_soil_biogeochem_mod;
  using jules_soil_mod::dzsoil;
  using jules_soil_mod::sm_levels;
  const double q10 = q10_soil;

  // min_factor = 1.7 and fsth_dry = 0.0 are initialised variables (implicitly SAVEd) in the Fortran: min_factor and
  // l_q10 are set once soil_bgc_model == 1pool is seen and keep that value. soil_bgc_model is fixed after the
  // namelists are read, so every call sees the same values: they are computed here per call, with no write to the
  // module variable and no static (the routine runs on several threads).
  const double min_factor = soil_bgc_model == soil_model_1pool ? 1.0 : 1.7;
  const bool lq10 = soil_bgc_model == soil_model_1pool ? true : l_q10;
  const double fsth_dry = 0.0;

  A2<double> sth_soil(1, land_pts, 1, sm_levels), fsth(1, land_pts, 1, sm_levels), ftemp(1, land_pts, 1, sm_levels);
  A1<double> fprf(1, land_pts);

  for (int n = 1; n <= dim_cs1; ++n)
    for (int k = 1; k <= dim_cslayer; ++k)
      for (int l = 1; l <= land_pts; ++l) resp_s(l, k, n) = 0.0;

  for (int j = 1; j <= sm_levels; ++j)
    for (int l = 1; l <= land_pts; ++l) fsth(l, j) = 0.0;

  // Soil moisture used in the respiration
  if (l_soil_resp_lev2) {
    for (int j = 1; j <= sm_levels; ++j)
      for (int l = 1; l <= land_pts; ++l) sth_soil(l, j) = sthu(l, j) + sthf(l, j);
  } else {
    for (int j = 1; j <= sm_levels; ++j)
      for (int l = 1; l <= land_pts; ++l) sth_soil(l, j) = sthu(l, j);
  }

  // Moisture dependence of the respiration
  for (int j = 1; j <= sm_levels; ++j) {
    for (int l = 1; l <= land_pts; ++l) {
      if (l_soil_point(l)) {
        const double sth_wilt = v_wilt(l, j) / v_sat(l, j);
        const double sth_opt = 0.5 * (1 + sth_wilt);
        const double sth_optl = fmin2(v_crit(l, j) / v_sat(l, j), sth_opt);
        const double sth_resp_min = sth_wilt * min_factor;
        fsth(l, j) = 0.2;
        if (cs_decomp_soil_moist_func == 1) {
          if (sth_soil(l, j) <= sth_optl) {
            fsth(l, j) = ((1 - fsth_dry) / sth_optl) * sth_soil(l, j) + fsth_dry;
          } else if (sth_soil(l, j) > sth_opt) {
            fsth(l, j) = ((1 - fsthsat_cs_decomp_opt1) / (1 - sth_opt)) * (1 - sth_soil(l, j)) +
                         fsthsat_cs_decomp_opt1;
          } else {
            fsth(l, j) = 1.0;
          }
        } else {
          if (sth_soil(l, j) > sth_resp_min && sth_soil(l, j) <= sth_opt) {
            fsth(l, j) = 0.2 + (0.8 * ((sth_soil(l, j) - sth_resp_min) / (sth_opt - sth_resp_min)));
          } else if (sth_soil(l, j) > sth_opt) {
            fsth(l, j) = 1 - (0.8 * (sth_soil(l, j) - sth_opt));
          }
        }
      }
    }
  }

  // Temperature dependence of the respiration
  if (lq10) {
    for (int j = 1; j <= sm_levels; ++j)
      for (int l = 1; l <= land_pts; ++l) ftemp(l, j) = frpow(q10, 0.1 * (tsoil(l, j) - 282.4));
  } else {
    for (int j = 1; j <= sm_levels; ++j) {
      for (int l = 1; l <= land_pts; ++l) {
        ftemp(l, j) = 0.0;
        if (tsoil(l, j) > 263.15) ftemp(l, j) = 47.9 / (1.0 + std::exp(106.0 / (tsoil(l, j) - 254.85)));
      }
    }
  }

  if (soil_bgc_model == soil_model_4pool) {
    for (int l = 1; l <= land_pts; ++l) fprf(l) = 0.6 + 0.4 * (1 - veg_frac(l));
  }

  // Soil respiration
  if (l_layeredC) {
    if (soil_bgc_model == soil_model_4pool) {
      for (int n = 1; n <= dim_cs1; ++n) {
        for (int l = 1; l <= land_pts; ++l) {
          resp_s(l, 1, n) = kaps_4pool[n - 1] * cs(l, 1, n) * fsth(l, 1) * ftemp(l, 1) * fprf(l) *
                            (std::exp(-0.5 * dzsoil[0] * tau_resp));
          for (int j = 2; j <= dim_cslayer; ++j) {
            double sum = 0.0;  // SUM(dzsoil(1:(j-1)))
            for (int q = 1; q <= j - 1; ++q) sum = sum + dzsoil[q - 1];
            resp_s(l, j, n) = kaps_4pool[n - 1] * cs(l, j, n) * fsth(l, j) * ftemp(l, j) * fprf(l) *
                              (std::exp(-(sum + 0.5 * dzsoil[j - 1]) * tau_resp));
          }
        }
      }
    } else {
      for (int l = 1; l <= land_pts; ++l) {
        resp_s(l, 1, 1) = kaps * cs(l, 1, 1) * fsth(l, 1) * ftemp(l, 1) * (std::exp(-0.5 * dzsoil[0] * tau_resp));
        for (int j = 2; j <= dim_cslayer; ++j) {
          double sum = 0.0;
          for (int q = 1; q <= j - 1; ++q) sum = sum + dzsoil[q - 1];
          resp_s(l, j, 1) = kaps * cs(l, j, 1) * fsth(l, j) * ftemp(l, j) *
                            (std::exp(-(sum + 0.5 * dzsoil[j - 1]) * tau_resp));
        }
      }
    }
  } else {
    if (soil_bgc_model == soil_model_4pool) {
      for (int n = 1; n <= dim_cs1; ++n) {
        for (int l = 1; l <= land_pts; ++l) {
          if (l_soil_resp_lev2) {
            resp_s(l, 1, n) = kaps_4pool[n - 1] * cs(l, 1, n) * fsth(l, 2) * ftemp(l, 2) * fprf(l);
          } else {
            resp_s(l, 1, n) = kaps_4pool[n - 1] * cs(l, 1, n) * fsth(l, 1) * ftemp(l, 1) * fprf(l);
          }
        }
      }
    } else {
      for (int l = 1; l <= land_pts; ++l) {
        if (l_soil_resp_lev2) {
          resp_s(l, 1, 1) = kaps * cs(l, 1, 1) * fsth(l, 2) * ftemp(l, 2);
        } else {
          resp_s(l, 1, 1) = kaps * cs(l, 1, 1) * fsth(l, 1) * ftemp(l, 1);
        }
      }
    }
  }
}

}  // namespace lfric::physics
