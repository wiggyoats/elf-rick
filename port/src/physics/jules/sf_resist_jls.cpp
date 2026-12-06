// sf_resist (JULES jules/science/surface/sf_resist_jls.f90).
#include "physics/jules/sf_resist_jls.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

#include "physics/fortran.hpp"
#include "physics/jules/modules/jules_science_fixes_mod.hpp"
#include "physics/jules/modules/jules_snow_mod.hpp"
#include "physics/jules/modules/jules_surface_mod.hpp"
#include "physics/jules/modules/theta_field_sizes_mod.hpp"
#include "physics/um/modules/water_constants_mod.hpp"

namespace lfric::physics {

namespace {
// jules_vegetation_mod: can_model default 4 (not set by jules_physics_init_mod or the case namelists).
constexpr int can_model = 4;
// jules_irrig_mod: l_soil_evap_irrig_separate default .false. (requires l_irrig_dmd, which is not ported).
constexpr bool l_soil_evap_irrig_separate = false;
}  // namespace

void sf_resist(int /*land_pts*/, int surft_pts, V1<int> land_index, V1<int> surft_index, bool cansnowtile,
               V1<double> canopy, V1<double> catch_, V1<double> ch, V1<double> dq, V1<double> epdt,
               V1<double> flake, V1<double> gc, V1<double> gcan_snow, V1<double> gc_stom_surft,
               V1<double> gc_irr_surft, V1<double> frac_irr_surft, V1<double> snowdep_surft,
               V1<double> snow_surft, V2<double> vshr, V1<double> tstar, V1<double> fracaero_t,
               V1<double> fracaero_s, V1<double> resfs, V1<double> resft, V1<double> resfs_stom,
               bool l_et_stom, bool l_et_stom_surft) {
  using namespace jules_science_fixes_mod;
  using jules_snow_mod::frac_snow_subl_melt;
  using jules_snow_mod::maskd;
  using jules_surface_mod::l_aggregate;
  using water_constants_mod::rho_ice;
  using water_constants_mod::tm;
  constexpr double epsilon0 = std::numeric_limits<double>::epsilon();  // EPSILON(0.0)
  const int t_i_length = theta_field_sizes::t_i_length;
  if (l_soil_evap_irrig_separate) throw std::runtime_error("sf_resist: l_soil_evap_irrig_separate not ported");

  for (int k = 1; k <= surft_pts; ++k) {
    const int l = surft_index(k);
    const int j = (land_index(l) - 1) / t_i_length + 1;
    const int i = land_index(l) - (j - 1) * t_i_length;

    if (i_fix_neg_snow == ip_fix_neg_snow_none || i_fix_neg_snow == ip_fix_neg_snow_none_corr) {
      // Original code
      fracaero_t(l) = 1.0;
      if (dq(l) < 0.0 && snowdep_surft(l) <= 0.0) fracaero_t(l) = 0.0;
      if (dq(l) < 0.0 && snowdep_surft(l) <= 0.0 && catch_(l) > 0.0)
        fracaero_t(l) = canopy(l) / (epdt(l) + catch_(l));
      if (snowdep_surft(l) > 0.0) {
        if (frac_snow_subl_melt == 1) {
          if (l_fix_snow_frac) {
            if (snowdep_surft(l) > std::sqrt(2.0 * epsilon0) / maskd) {
              fracaero_t(l) = 1.0 - std::exp(-maskd * snowdep_surft(l)) * (1.0 - fracaero_t(l));
            } else {
              fracaero_t(l) = fracaero_t(l) + (1.0 - fracaero_t(l)) * maskd * snowdep_surft(l);
            }
          } else {
            fracaero_t(l) = 1.0 - std::exp(-maskd * snowdep_surft(l));
          }
        }
      }
      fracaero_t(l) = fmin2(fracaero_t(l), 1.0);
    } else {  // ip_fix_neg_snow_v1, v2, v3
      if (dq(l) >= 0.0) {
        fracaero_t(l) = 1.0;
        if (tstar(l) > tm) {
          fracaero_s(l) = 0.0;
        } else {
          fracaero_s(l) = 1.0;
        }
      } else {
        if (catch_(l) > 0.0) {
          fracaero_t(l) = canopy(l) / (epdt(l) + catch_(l));
        } else {
          fracaero_t(l) = 0.0;
        }
        double msk_sndpth = fmax2(snowdep_surft(l), snow_surft(l) / rho_ice);
        if (msk_sndpth > 0.0) {
          if (frac_snow_subl_melt == 1) {
            msk_sndpth = maskd * msk_sndpth;
            if (msk_sndpth > std::sqrt(2.0 * epsilon0)) {
              fracaero_s(l) = 1.0 - std::exp(-msk_sndpth);
            } else {
              fracaero_s(l) = msk_sndpth;
            }
          } else {
            fracaero_s(l) = 1.0;
          }
          fracaero_t(l) = fracaero_s(l) + (1.0 - fracaero_s(l)) * fracaero_t(l);
        } else {
          fracaero_s(l) = 0.0;
        }
      }
    }

    resfs(l) = gc(l) / (gc(l) + ch(l) * vshr(i, j));
    // l_soil_evap_irrig_separate is .false. (checked above)
    if (l_et_stom || l_et_stom_surft) {
      resfs_stom(l) = gc_stom_surft(l) / (gc_stom_surft(l) + ch(l) * vshr(i, j));
    }
    if (i_fix_neg_snow == ip_fix_neg_snow_v3 && (!l_aggregate && can_model == 4) && cansnowtile) {
      resft(l) = flake(l) + (1.0 - flake(l)) *
                                (fracaero_t(l) - fracaero_s(l) +
                                 fracaero_s(l) * gcan_snow(l) / (gcan_snow(l) + ch(l) * vshr(i, j)) +
                                 (1.0 - fracaero_t(l)) * resfs(l));
    } else {
      resft(l) = flake(l) + (1.0 - flake(l)) * (fracaero_t(l) + (1.0 - fracaero_t(l)) * resfs(l));
    }
  }

  if (i_fix_neg_snow == ip_fix_neg_snow_none || i_fix_neg_snow == ip_fix_neg_snow_none_corr ||
      i_fix_neg_snow == ip_fix_neg_snow_v1 || i_fix_neg_snow == ip_fix_neg_snow_v2) {
    // RESFT < 1 for snow on canopy if canopy snow model used, so re-calculate.
    if (!l_aggregate && can_model == 4) {
      if (cansnowtile) {
        for (int k = 1; k <= surft_pts; ++k) {
          const int l = surft_index(k);
          if (snow_surft(l) > 0.0) {
            const int j = (land_index(l) - 1) / t_i_length + 1;
            const int i = land_index(l) - (j - 1) * t_i_length;
            fracaero_t(l) = 0.0;
            resfs(l) = gc(l) / (gc(l) + ch(l) * vshr(i, j));
            resft(l) = resfs(l);
          }
        }
      }
    }
  }
}

}  // namespace lfric::physics
