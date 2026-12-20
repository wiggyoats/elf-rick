// cv_parcel_neutral_dil (UM convection/cv_parcel_neutral_dil.f90), l_dilute = false branch.
#include "science/physics_schemes/um/cv_parcel_neutral_dil.hpp"

#include <stdexcept>

#include "support/fortran.hpp"
#include "science/physics_schemes/um/modules/bl_option_mod.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"

namespace lfric::physics {

void cv_parcel_neutral_dil(int nunstable, V1<int> nlcl_c, V1<int> k_plume, bool l_dilute, V1<double> z_lcl_c,
                           V1<double> thv_pert, V2<double> z_full_c, V2<double> z_half_c,
                           V2<double> exner_theta_levels_c, V2<double> buoyancy, V2<double> buoyancy_dil,
                           V2<double> t_dens_env, V2<double> dqsatdz, V1<double> zh_c, V1<int> k_max,
                           V1<int> k_max_dil, V1<int> k_neutral, V1<int> k_neutral_dil, V1<double> max_buoy,
                           V1<double> max_buoy_dil, V1<double> ql_ad_c, V1<double> delthvu_c, V1<double> cape_c,
                           V1<double> cin_c) {
  using bl_option_mod::one;
  using bl_option_mod::zero;
  (void)k_max_dil; (void)k_neutral_dil; (void)max_buoy_dil; (void)buoyancy_dil; (void)z_full_c;
  const int model_levels = nlsizes_namelist_mod::model_levels;
  const double g = planet_constants_mod::g;
  if (l_dilute) throw std::runtime_error("cv_parcel_neutral_dil: l_dilute not ported");
  A1<int> topprof(1, nunstable);
  A1<double> dtv_min(1, nunstable);
  for (int ii = 1; ii <= nunstable; ++ii) {
    topprof(ii) = 0;
    k_max(ii) = 1;
    k_neutral(ii) = 1;
    dtv_min(ii) = zero;
    max_buoy(ii) = zero;
    delthvu_c(ii) = zero;
    ql_ad_c(ii) = zero;
    cape_c(ii) = zero;
    cin_c(ii) = zero;
    for (int k = 2; k <= model_levels; ++k) {
      if (!topprof(ii) && k > k_plume(ii)) {
        if (buoyancy(ii, k) > max_buoy(ii)) {
          max_buoy(ii) = buoyancy(ii, k);
          k_max(ii) = k;
        }
        if ((buoyancy(ii, k) <= -thv_pert(ii)) || (k > model_levels - 1)) {
          k_neutral(ii) = k - 1;
          topprof(ii) = 1;
          zh_c(ii) = z_half_c(ii, k);
          if (delthvu_c(ii) > zero) delthvu_c(ii) = delthvu_c(ii) - dtv_min(ii) * (z_half_c(ii, k) - z_lcl_c(ii));
        }
      }
      if (k > nlcl_c(ii) && k < model_levels) {
        const double dz = z_half_c(ii, k + 1) - z_half_c(ii, k);
        const double inc = g * buoyancy(ii, k) * dz / t_dens_env(ii, k);
        if (!topprof(ii)) {
          if (inc < zero) cin_c(ii) = cin_c(ii) + inc;
          else cape_c(ii) = cape_c(ii) + inc;
          ql_ad_c(ii) = -one * dqsatdz(ii, k) * (z_half_c(ii, k + 1) - z_half_c(ii, nlcl_c(ii) + 1));
          dtv_min(ii) = fmin2(dtv_min(ii), buoyancy(ii, k) / exner_theta_levels_c(ii, k));
          delthvu_c(ii) = delthvu_c(ii) + buoyancy(ii, k) * dz / exner_theta_levels_c(ii, k);
        }
      }
    }
  }
}

}  // namespace lfric::physics
