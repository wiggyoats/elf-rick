// lsp_fall (UM large_scale_precipitation/lsp_fall.f90).
// Ported: lsp_fall, lsp_fall_ice (without crystals, l_mcr_qcf2 and the falling-ice cloud-fraction
// shear terms), lsp_fall_rain. lsp_fall_graupel.
#include "support/scratch_alloc.hpp"
#include "science/physics_schemes/um/lsp_fall.hpp"

#include <cmath>
#include <stdexcept>
#include <vector>

#include "support/fortran32.hpp"
#include "science/physics_schemes/um/lsp_moments.hpp"
#include "science/physics_schemes/um/lsp_sedim_eulexp.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/lsprec_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_bypass_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"

namespace lfric::physics {

using namespace lsprec_mod;

namespace {

// lsp_fall_mod: lsp_fall_ice
void lsp_fall_ice(int points, const float* rho, const float* rhor, const float* t, float* qcf_agg_0,
                  float* qcf_cry_0, const float* cfice, const float* cficei, const float* cfl, float* vf_agg,
                  float* vf_cry, const float* corr, const float* tcgi, const float* tcgci, const float* snow_agg,
                  const float* snow_cry, float* vm_used, const float* dhi, const float* dhir, const float* frac_agg,
                  float* snowt_agg, float* snowt_cry, float* d_qcf_agg_dt, float* d_qcf_cry_dt,
                  const float* frac_ice_above, float* frac_ice_fall, float* cftransfer, float* cfftransfer,
                  float* cf, float* cff, const float* area_clear, const float* area_ice, const float* ukp1,
                  const float* uk, const float* vkp1, const float* vk, float one_over_tsi,
                  const float* r_theta_levels_c, const float* fv_cos_theta_latitude_c, const bool* l_use_agg_vt,
                  float one_over_tsi_unused) {
  (void)tcgi; (void)tcgci; (void)one_over_tsi_unused;
  using mphys_inputs_mod::l_mcr_qcf2;
  using mphys_inputs_mod::l_mcr_qgraup;
  using mphys_inputs_mod::l_psd;
  using mphys_inputs_mod::l_diff_icevt;
  using mphys_inputs_mod::l_warm_new;
  if (mphys_bypass_mod::l_crystals) throw std::runtime_error("lsp_fall_ice: l_crystals not ported");
  if (l_mcr_qcf2) throw std::runtime_error("lsp_fall_ice: l_mcr_qcf2 not ported");
  if (!l_psd || !l_diff_icevt) throw std::runtime_error("lsp_fall_ice: not generic PSD not ported");

  svec<float> m_bi_di(points), m_bic_dic(points), qcf_cry(points), qcf_agg(points), fqi_agg(points),
      fqi_cry(points), deltacf(points), deltacff(points), save_vf_agg(points);
  float mixratio_fromabove, fqirqi2_agg, fqirqi_agg, fqirqi_cry;

  lsp_moments(points, rho, t, qcf_agg_0, cficei, cx[182], m_bic_dic.data());
  lsp_moments(points, rho, t, qcf_agg_0, cficei, cx[82], m_bi_di.data());

  for (int i = 1; i <= points; ++i) {
    qcf_cry[i - 1] = qcf_cry_0[i - 1];
    qcf_agg[i - 1] = qcf_agg_0[i - 1];
    // Save the fall speed coming in from the layer above (vf_cry is not used: no crystals)
    save_vf_agg[i - 1] = vf_agg[i - 1];
  }

  for (int i = 1; i <= points; ++i) {
    const int j = i - 1;
    if (qcf_agg[j] > m0) {
      if (l_use_agg_vt[j]) {
        fqi_agg[j] = constp[82] * corr[j] * m_bi_di[j] / (rho[j] * qcf_agg[j] * cficei[j]);
      } else {
        fqi_agg[j] = constp[182] * corr[j] * m_bic_dic[j] / (rho[j] * qcf_agg[j] * cficei[j]);
      }
    } else {
      fqi_agg[j] = zero;
    }
  }
  for (int i = 1; i <= points; ++i) vm_used[i - 1] = fqi_agg[i - 1];

  // l_crystals is .false.: fqi_cry = 0
  for (int i = 1; i <= points; ++i) fqi_cry[i - 1] = zero;

  for (int i = 1; i <= points; ++i) {
    const int j = i - 1;
    mixratio_fromabove = (snow_agg[j] + snow_cry[j]) * dhi[j] * rhor[j];
    if ((qcf_cry[j] + qcf_agg[j] + mixratio_fromabove) > m0) {
      fqi_cry[j] = (fqi_cry[j] * (qcf_cry[j] + qcf_agg[j]) + vf_agg[j] * mixratio_fromabove) /
                   (qcf_cry[j] + qcf_agg[j] + mixratio_fromabove);
      fqi_agg[j] = (fqi_agg[j] * (qcf_cry[j] + qcf_agg[j]) + vf_agg[j] * mixratio_fromabove) /
                   (qcf_cry[j] + qcf_agg[j] + mixratio_fromabove);
      vf_agg[j] = fqi_cry[j] * (one - frac_agg[j]) + fqi_agg[j] * frac_agg[j];
    } else {
      vf_agg[j] = zero;
    }

    fqirqi2_agg = std::exp(-fqi_agg[j] * dhi[j]);

    if (fqi_agg[j] > zero) {
      fqirqi_agg = snow_agg[j] + dhir[j] * (rho[j] * qcf_agg[j] - snow_agg[j] / fqi_agg[j]) * (one - fqirqi2_agg);
      qcf_agg[j] = snow_agg[j] * rhor[j] / fqi_agg[j] * (one - fqirqi2_agg) + qcf_agg[j] * fqirqi2_agg;
    } else {
      fqirqi_agg = zero;
      qcf_agg[j] = snow_agg[j] * rhor[j] * dhi[j];
    }

    // fqi_cry(i) > zero .and. l_crystals: l_crystals is .false.
    fqirqi_cry = zero;
    qcf_cry[j] = snow_cry[j] * rhor[j] * dhi[j];

    snowt_cry[j] = snowt_cry[j] + fqirqi_cry;
    snowt_agg[j] = snowt_agg[j] + fqirqi_agg;
  }

  for (int i = 1; i <= points; ++i) {
    const int j = i - 1;
    if ((qcf_cry[j] + qcf_agg[j]) > zero) {
      using cloud_inputs_mod::falliceshear_method;
      float temp3, overhang, mwfv, dudz, dvdz, shear, horiz_scale, lateral_disp, cff_perimeter;
      if (falliceshear_method == cloud_inputs_mod::original_but_wrong) {
        // This incorrectly uses the fall velocities in THIS layer rather than those from the layer ABOVE.
        temp3 = dhi[j] * vf_agg[j];
        overhang = fmax2(frac_ice_above[j] - cff[j], zero);
        if (temp3 > zero) {
          overhang = overhang + wind_shear_factor / temp3 * timestep_mp;
        }
        overhang = fmin2(overhang, one - cff[j]);
        temp3 = fmin2(fmax2(temp3, zero), one);
        temp3 = temp3 * overhang;
        deltacff[j] = temp3;
        if (temp3 <= zero) {
          deltacf[j] = temp3 * area_ice[j] * cficei[j];
        } else if (cfice[j] < one) {
          deltacf[j] = fmin2(temp3, area_clear[j]);
        }
      } else if (falliceshear_method == cloud_inputs_mod::real_shear) {
        mwfv = save_vf_agg[j];
        temp3 = mwfv * dhi[j];
        temp3 = fmax2(temp3, zero);
        overhang = fmax2(frac_ice_above[j] - cff[j], zero);
        // real_shear
        dudz = (ukp1[j] - uk[j]);
        dvdz = (vkp1[j] - vk[j]);
        shear = std::sqrt((dudz * dudz) + (dvdz * dvdz));
        horiz_scale = std::sqrt(r_theta_levels_c[j] * delta_lambda * r_theta_levels_c[j] * delta_phi *
                                fv_cos_theta_latitude_c[j]);
        lateral_disp = shear * timestep_mp;
        overhang = overhang + (lateral_disp / horiz_scale);
        deltacff[j] = fmin2(temp3 * overhang, one - cff[j]);
        cff_perimeter = -(two * cff[j] * cff[j]) + (two * cff[j]);
        deltacff[j] = deltacff[j] + (cff_spread_rate * cff_perimeter * timestep_mp);
        deltacff[j] = fmin2(deltacff[j], one - cff[j]);
        if (cfice[j] < one) {
          deltacf[j] = fmin2(deltacff[j], area_clear[j]);
        } else if (cfice[j] >= one) {
          deltacf[j] = zero;
        }
      } else {
        throw std::runtime_error("lsp_fall_ice: falliceshear_method not ported");
      }
    } else {
      deltacff[j] = -cff[j];
      deltacf[j] = (cfl[j] - cf[j]);
    }
  }

  for (int i = 1; i <= points; ++i) {
    const int j = i - 1;
    cf[j] = cf[j] + deltacf[j];
    cff[j] = cff[j] + deltacff[j];
    cftransfer[j] = cftransfer[j] + deltacf[j] * one_over_tsi;
    cfftransfer[j] = cfftransfer[j] + deltacff[j] * one_over_tsi;
    d_qcf_cry_dt[j] = d_qcf_cry_dt[j] + (qcf_cry[j] - qcf_cry_0[j]) * one_over_tsi;
    d_qcf_agg_dt[j] = d_qcf_agg_dt[j] + (qcf_agg[j] - qcf_agg_0[j]) * one_over_tsi;
    qcf_cry_0[j] = qcf_cry[j];
    qcf_agg_0[j] = qcf_agg[j];
    frac_ice_fall[j] = cff[j];
  }
  (void)vf_cry;
}

}  // namespace

// lsp_fall
void lsp_fall(int points, float* qcf_cry_0, float* qcf_agg_0, const float* frac_agg, float* qrain_0, float* qgraup_0,
              const float* t, const float* snow_agg, const float* snow_cry, const float* rainrate,
              const float* grauprate, float* snowt_agg, float* snowt_cry, float* rainratet, float* graupratet,
              float* vf_agg, float* vf_cry, float* vf_rain, float* vf_graup, const float* area_clear,
              const float* area_ice, const float* cfice, const float* cficei, const float* frac_ice_above,
              float* frac_ice_fall, float* cf, float* cfl, float* cff, const float* rho, const float* rhor,
              const float* tcgi, const float* tcgci, const float* corr, const float* dhi, const float* dhir,
              const float* rainfrac, float* d_qcf_cry_dt, float* d_qcf_agg_dt, float* d_qrain_dt,
              float* d_qgraup_dt, float one_over_tsi, float* cftransfer, float* cfftransfer, const float* uk,
              const float* vk, const float* ukp1, const float* vkp1, const float* r_theta_levels_c,
              const float* fv_cos_theta_latitude_c, const bool* l_use_agg_vt, float* vm_used) {
  (void)qgraup_0; (void)grauprate; (void)graupratet; (void)vf_graup; (void)d_qgraup_dt;
  // lsp_fall_ice(..., cfl, ..., cftransfer, cfftransfer, cf, cff, ...) : cf, cfl, cff here are the
  // cfkeep, cfliqkeep, cficekeep of lsp_ice
  lsp_fall_ice(points, rho, rhor, t, qcf_agg_0, qcf_cry_0, cfice, cficei, cfl, vf_agg, vf_cry, corr, tcgi, tcgci,
               snow_agg, snow_cry, vm_used, dhi, dhir, frac_agg, snowt_agg, snowt_cry, d_qcf_agg_dt, d_qcf_cry_dt,
               frac_ice_above, frac_ice_fall, cftransfer, cfftransfer, cf, cff, area_clear, area_ice, ukp1, uk, vkp1,
               vk, one_over_tsi, r_theta_levels_c, fv_cos_theta_latitude_c, l_use_agg_vt, 0.0f);

  if (mphys_inputs_mod::l_mcr_qrain) {
    lsp_fall_rain(points, qrain_0, rho, rhor, corr, dhi, dhir, rainrate, rainratet, vf_rain, one_over_tsi, rainfrac,
                  d_qrain_dt);
  }
  if (mphys_inputs_mod::l_mcr_qgraup) {
    lsp_fall_graupel(points, qgraup_0, rho, rhor, corr, dhi, dhir, grauprate, graupratet, vf_graup, one_over_tsi,
                     rainfrac, d_qgraup_dt);
  }
}

// lsp_fall_mod: lsp_fall_graupel
void lsp_fall_graupel(int points, float* qgraup_0, const float* rho, const float* rhor, const float* corr,
                      const float* dhi, const float* dhir, const float* grauprate, float* graupratet, float* vf_graup,
                      float one_over_tsi, const float* rainfrac, float* d_qgraup_dt) {
  svec<float> qgraup(points), fqi_graup(points);
  svec<int> ix(points + 1);
  int npts = 0;

  for (int i = 1; i <= points; ++i) {
    qgraup[i - 1] = qgraup_0[i - 1];
    if (qgraup[i - 1] > m0) {
      npts = npts + 1;
      ix[npts] = i;
    } else {
      fqi_graup[i - 1] = zero;
    }
  }

  if (mphys_inputs_mod::l_subgrid_graupel_frac) {
    for (int c = 1; c <= npts; ++c) {
      const int j = ix[c] - 1;
      fqi_graup[j] = constp[64] * corr[j] * frpow(rho[j] * qgraup[j] * constp[65] / rainfrac[j], cx[63]);
    }
  } else {
    for (int c = 1; c <= npts; ++c) {
      const int j = ix[c] - 1;
      fqi_graup[j] = constp[64] * corr[j] * frpow(rho[j] * qgraup[j] * constp[65], cx[63]);
    }
  }

  for (int i = 1; i <= points; ++i) graupratet[i - 1] = zero;

  lsp_sedim_eulexp(points, m0, dhi, dhir, rho, rhor, grauprate, fqi_graup.data(), qgraup.data(), vf_graup,
                   graupratet);

  for (int i = 1; i <= points; ++i) {
    const int j = i - 1;
    d_qgraup_dt[j] = d_qgraup_dt[j] + (qgraup[j] - qgraup_0[j]) * one_over_tsi;
    qgraup_0[j] = qgraup[j];
  }
}

// lsp_fall_rain
void lsp_fall_rain(int points, float* qrain_0, const float* rho, const float* rhor, const float* corr,
                   const float* dhi, const float* dhir, const float* rainrate, float* rainratet, float* vf_rain,
                   float one_over_tsi, const float* rainfrac, float* d_qrain_dt) {
  using mphys_inputs_mod::l_mcr_qcf2;
  using mphys_inputs_mod::l_mcr_qgraup;
  using mphys_inputs_mod::l_psd;
  using mphys_inputs_mod::l_diff_icevt;
  using mphys_inputs_mod::l_warm_new;
  if (!l_warm_new) throw std::runtime_error("lsp_fall_rain: .not. l_warm_new not ported");
  svec<float> qrain(points), fqi_rain(points);
  svec<int> ix(points + 1);
  int npts = 0;
  float lamr;
  double lamrh1, lamrh2;

  for (int i = 1; i <= points; ++i) {
    qrain[i - 1] = qrain_0[i - 1];
    if (qrain[i - 1] > m0) {
      npts = npts + 1;
      ix[npts] = i;
    } else {
      fqi_rain[i - 1] = zero;
    }
  }

  for (int c = 1; c <= npts; ++c) {
    const int i = ix[c];
    const int j = i - 1;
    lamr = frpow(one / (qrain[j] * rho[j] * constp[50] / rainfrac[j]), cx[52]);
    lamrh1 = lamr + cx[56];
    lamrh2 = lamr + cx[57];
    fqi_rain[j] = ((frpow(lamr, cx[45]) / constp[53]) * corr[j]) *
                  ((constp[54] / frpow(lamrh1, double(cx[59]))) + (constp[55] / frpow(lamrh2, double(cx[60]))));
    if (fqi_rain[j] < 0.001f) {
      fqi_rain[j] = 0.001f;
    }
  }

  for (int i = 1; i <= points; ++i) rainratet[i - 1] = zero;

  lsp_sedim_eulexp(points, m0, dhi, dhir, rho, rhor, rainrate, fqi_rain.data(), qrain.data(), vf_rain, rainratet);

  for (int i = 1; i <= points; ++i) {
    const int j = i - 1;
    d_qrain_dt[j] = d_qrain_dt[j] + (qrain[j] - qrain_0[j]) * one_over_tsi;
    qrain_0[j] = qrain[j];
  }
}

}  // namespace lfric::physics
