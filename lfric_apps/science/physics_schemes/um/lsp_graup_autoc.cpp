// lsp_graup_autoc (UM large_scale_precipitation/lsp_graup_autoc.f90).
#include "support/scratch_alloc.hpp"
#include "science/physics_schemes/um/lsp_graup_autoc.hpp"

#include <vector>

#include "support/fortran32.hpp"
#include "science/physics_schemes/um/lsp_combine_precfrac.hpp"
#include "science/physics_schemes/um/modules/lsprec_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"

namespace lfric::physics {

using namespace lsprec_mod;

// lsp_graup_autoc
void lsp_graup_autoc(int points, float timestep, const float* qrain, float* qcf_agg, float* qgraup, const float* t,
                     const float* rho, const float* psacw, const float* psdep, float* ptransfer,
                     const float* agg_nofall, float one_over_tsi, const float* area_mix, const float* area_mix_orog,
                     const bool* l_enh_rime, float* dqprec_mix, float* dqprec_ice, float* dqprec_new,
                     const float* rain_mix, const float* rain_ice, float* rain_new, float* precfrac_k) {
  using mphys_inputs_mod::gr_field_psd;
  using mphys_inputs_mod::graupel_option;
  using mphys_inputs_mod::i_homog_areas;
  using mphys_inputs_mod::i_sg_correl;
  using mphys_inputs_mod::i_update_precfrac;
  using mphys_inputs_mod::l_mcr_precfrac;
  using mphys_inputs_mod::l_orogrime;
  using mphys_inputs_mod::l_subgrid_graupel_frac;
  svec<float> dqi(points), area_inc(points), qprec(points);
  svec<char> l_calc(points);
  float ff, ff_ratio, area_new, frac, tmp;
  constexpr float ff_lower = 0.05f, ff_upper = 0.75f, ff_coeff = 0.028f, ff_thresh = 5.0f;

  for (int i = 1; i <= points; ++i) {
    const int j = i - 1;
    if (rho[j] * qcf_agg[j] * agg_nofall[j] > auto_graup_qcf_thresh && t[j] < (zerodegc + auto_graup_t_thresh)) {
      l_calc[j] = true;
      if (graupel_option == gr_field_psd) {
        ff_ratio = psacw[j] / psdep[j];
        if (ff_ratio >= ff_thresh) {
          ff = (ff_ratio - ff_thresh) * ff_coeff + ff_lower;
          ff = fmax2(ff_lower, fmin2(ff_upper, ff));
          dqi[j] = ff * fmax2(zero, psacw[j] - psdep[j]);
        } else {
          dqi[j] = zero;
        }
      } else {
        dqi[j] = auto_graup_coeff * fmax2(zero, psacw[j] - psdep[j]);
      }
      dqi[j] = fmin2(dqi[j] * timestep, qcf_agg[j]);
      ptransfer[j] = ptransfer[j] + dqi[j] * one_over_tsi;
      qgraup[j] = qgraup[j] + dqi[j];
      qcf_agg[j] = qcf_agg[j] - dqi[j];
    } else {
      l_calc[j] = false;
      dqi[j] = zero;
    }
  }

  if (l_mcr_precfrac && l_subgrid_graupel_frac) {
    if (i_update_precfrac == i_homog_areas) {
      if (l_orogrime) {
        for (int i = 1; i <= points; ++i) {
          const int j = i - 1;
          if (l_calc[j]) {
            if (l_enh_rime[j]) {
              tmp = one / fmax2(area_mix_orog[j], small_number);
              frac = area_mix_orog[j];
              if (frac > zero) {
                dqprec_mix[j] = dqprec_mix[j] + dqi[j] * fmin2(rain_mix[j], frac) * tmp;
                frac = frac - rain_mix[j];
              }
              if (frac > zero) {
                dqprec_ice[j] = dqprec_ice[j] + dqi[j] * fmin2(rain_ice[j], frac) * tmp;
                frac = frac - rain_ice[j];
              }
              if (frac > zero) {
                dqprec_new[j] = dqprec_new[j] + dqi[j] * frac * tmp;
                rain_new[j] = fmax2(rain_new[j], frac);
              }
            } else {
              tmp = one / fmax2(area_mix[j], small_number);
              frac = area_mix[j];
              if (frac > zero) {
                dqprec_mix[j] = dqprec_mix[j] + dqi[j] * fmin2(rain_mix[j], frac) * tmp;
                frac = frac - rain_mix[j];
              }
              if (frac > zero) {
                dqprec_new[j] = dqprec_new[j] + dqi[j] * frac * tmp;
                rain_new[j] = fmax2(rain_new[j], frac);
              }
            }
          }
        }
      } else {
        for (int i = 1; i <= points; ++i) {
          const int j = i - 1;
          if (l_calc[j]) {
            area_new = fmax2(zero, area_mix[j] - rain_mix[j]);
            frac = area_new / fmax2(area_mix[j], small_number);
            dqprec_new[j] = dqprec_new[j] + frac * dqi[j];
            dqprec_mix[j] = dqprec_mix[j] + (one - frac) * dqi[j];
            rain_new[j] = fmax2(rain_new[j], area_new);
          }
        }
      }
    } else if (i_update_precfrac == i_sg_correl) {
      for (int i = 1; i <= points; ++i) {
        const int j = i - 1;
        qprec[j] = fmax2(qgraup[j] - dqi[j], zero);
        dqi[j] = fmax2(qgraup[j], zero) - qprec[j];
        qprec[j] = qprec[j] + fmax2(qrain[j], zero);
      }
      if (l_orogrime) {
        for (int i = 1; i <= points; ++i) {
          const int j = i - 1;
          if (l_enh_rime[j]) {
            area_inc[j] = area_mix_orog[j];
          } else {
            area_inc[j] = area_mix[j];
          }
        }
      } else {
        for (int i = 1; i <= points; ++i) area_inc[i - 1] = area_mix[i - 1];
      }
      lsp_combine_precfrac(points, qprec.data(), dqi.data(), precfrac_k, area_inc.data());
    }
  }
}

}  // namespace lfric::physics
