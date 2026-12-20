// lsp_init (UM large_scale_precipitation/lsp_init.f90).
// Ported: the UM microphysics without crystals (l_crystals), with prognostic rain, no second ice
// prognostic (l_mcr_qcf2), graupel and precfrac, l_mr_physics, the generic ice PSD (l_psd, l_diff_icevt).
#include "support/scratch_alloc.hpp"
#include "science/physics_schemes/um/lsp_init.hpp"

#include <stdexcept>
#include <vector>

#include "support/fortran32.hpp"
#include "science/physics_schemes/um/lsp_moments.hpp"
#include "science/physics_schemes/um/modules/gen_phys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/lsprec_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_bypass_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"

namespace lfric::physics {

using namespace lsprec_mod;
using lsprec_mod::lc;

// lsp_init
void lsp_init(int points, float /*timestep*/, float timestep_mp, const float* t, const float* p, const float* cttemp,
              const float* deltaz, const float* rhodz_dry, const float* rhodz_moist, float* rho, float* rhor,
              float* dhi, float* dhir, const float* qcf, const float* qcf2, float* /*qrain*/, float* qgraup,
              float* rainrate, float* qcf_agg, float* qcf_cry, float* qcf_tot, float* frac_agg, float* qs,
              float* qsl, float* esi, float* esw, float* cf_transfer_diag, float* cfl_transfer_diag,
              float* cff_transfer_diag, float* rf_transfer_diag, float* snow_cry, float* snow_agg,
              float* snowt_cry, float* snowt_agg, float* rainratet, float* graupratet, float* lheat_correc_liq,
              float* lheat_correc_ice, float* corr, float* corr2, float* rocor, float* agg_nofall,
              float* cry_nofall, float* rain_nofall, float* graup_nofall, float* tcg, float* tcgi, float* tcgc,
              float* tcgci, float* tcgg, float* tcggi, const float* cficekeep, float* vm_cry, float* vm_agg,
              bool* l_use_agg_vt, float* vm_used, float* graut_psdep, float* graut_psacw, float* psacw_prev,
              float* rainfrac, const float* precfrac_k) {
  (void)qcf2;
  (void)snow_agg;
  (void)cttemp;
  (void)rainrate;
  (void)tcgc;
  (void)tcgci;
  using mphys_inputs_mod::l_mcr_qcf2;
  using mphys_inputs_mod::l_mcr_qrain;
  using mphys_inputs_mod::l_mcr_qgraup;
  using mphys_inputs_mod::l_mcr_precfrac;
  using mphys_inputs_mod::l_diff_icevt;
  using mphys_inputs_mod::l_psd;
  if (mphys_bypass_mod::l_crystals) throw std::runtime_error("lsp_init: l_crystals not ported");
  if (l_mcr_qcf2) throw std::runtime_error("lsp_init: l_mcr_qcf2 not ported");
  if (!l_mcr_qrain) throw std::runtime_error("lsp_init: .not. l_mcr_qrain not ported");
  if (!gen_phys_inputs_mod::l_mr_physics) throw std::runtime_error("lsp_init: .not. l_mr_physics not ported");
  if (!(l_diff_icevt && l_psd)) throw std::runtime_error("lsp_init: .not. (l_diff_icevt .and. l_psd) not ported");

  const float rho1 = one;
  svec<float> corr_in(points), corr2_in(points), rocor_in(points), tcg_in(points), tcgi_in(points),
      m_bic_dic(points), m_bi_di(points), cfice(points), cficei(points), corr_out(points), corr2_out(points),
      rocor_out(points), tcg_out(points), tcgi_out(points);

  for (int i = 1; i <= points; ++i) {
    const int j = i - 1;
    snowt_cry[j] = zero;
    snowt_agg[j] = zero;
    rainratet[j] = zero;
    graupratet[j] = zero;
    cf_transfer_diag[j] = zero;
    cfl_transfer_diag[j] = zero;
    cff_transfer_diag[j] = zero;
    rf_transfer_diag[j] = zero;
    vm_cry[j] = zero;
    vm_agg[j] = zero;
    vm_used[j] = zero;
    l_use_agg_vt[j] = false;
    graut_psdep[j] = zero;
    graut_psacw[j] = zero;
    psacw_prev[j] = zero;
  }

  if (!l_mcr_qgraup) {
    for (int i = 1; i <= points; ++i) qgraup[i - 1] = zero;
  }

  // .not. l_mcr_qcf2 and .not. l_crystals
  for (int i = 1; i <= points; ++i) {
    const int j = i - 1;
    frac_agg[j] = one;
    qcf_cry[j] = zero;
    qcf_agg[j] = qcf[j];
    snow_cry[j] = zero;
  }

  for (int i = 1; i <= points; ++i) qcf_tot[i - 1] = qcf_cry[i - 1] + qcf_agg[i - 1];

  // l_mcr_qrain: nothing to do for the rain mixing ratio

  // l_mr_physics
  qsat_mix(qs, t, p, points);
  qsat_wat_mix(qsl, t, p, points);

  for (int i = 1; i <= points; ++i) {
    const int j = i - 1;
    esi[j] = qs[j] * p[j] * recip_epsilon;
    esw[j] = qsl[j] * p[j] * recip_epsilon;
    rho[j] = rhodz_dry[j] / deltaz[j];
    rhor[j] = one / rho[j];
    lheat_correc_liq[j] = one / (one + repsilon * fipow(lc, 2) * qsl[j] / (cp * r * fipow(t[j], 2)));
    lheat_correc_ice[j] = one / (one + repsilon * fipow(lc + lf, 2) * qs[j] / (cp * r * fipow(t[j], 2)));
    dhi[j] = timestep_mp / deltaz[j];
    dhir[j] = one / dhi[j];
  }

  for (int i = 1; i <= points; ++i) {
    const int j = i - 1;
    corr_in[j] = rho1 * deltaz[j] / rhodz_moist[j];
    corr2_in[j] = (t[j] * (one / zerodegc));
  }
  // powr_v
  for (int i = 0; i < points; ++i) corr[i] = frpow(corr_in[i], 0.4f);
  for (int i = 0; i < points; ++i) corr2[i] = frpow(corr2_in[i], cpwr);

  // l_diff_icevt .and. l_psd
  for (int i = 1; i <= points; ++i) {
    const int j = i - 1;
    cfice[j] = fmax2(cficekeep[j], 0.001f);
    cficei[j] = one / cfice[j];
  }
  lsp_moments(points, rho, t, qcf, cficei.data(), cx[182], m_bic_dic.data());
  lsp_moments(points, rho, t, qcf, cficei.data(), cx[82], m_bi_di.data());
  for (int i = 1; i <= points; ++i) {
    const int j = i - 1;
    if (qcf[j] > m0) {
      vm_cry[j] = constp[182] * corr[j] * m_bic_dic[j] / (rho[j] * qcf[j] * cficei[j]);
      vm_agg[j] = constp[82] * corr[j] * m_bi_di[j] / (rho[j] * qcf[j] * cficei[j]);
      if (vm_cry[j] <= vm_agg[j]) {
        l_use_agg_vt[j] = false;
      } else {
        l_use_agg_vt[j] = true;
      }
    }
    if (qcf[j] <= m0) {
      l_use_agg_vt[j] = false;
    }
  }

  for (int i = 1; i <= points; ++i) {
    const int j = i - 1;
    corr2[j] = corr2[j] * (tcor1 / (t[j] + tcor2));
    rocor_in[j] = rhodz_moist[j] / deltaz[j] * corr[j] * corr2[j];
  }
  for (int i = 0; i < points; ++i) rocor[i] = frpow(rocor_in[i], half);

  for (int i = 1; i <= points; ++i) {
    const int j = i - 1;
    tcg_in[j] = -cx[32] * fmax2(t[j] - zerodegc, t_agg_min);
    tcgi_in[j] = -tcg_in[j];
  }
  for (int i = 0; i < points; ++i) tcg[i] = std::exp(tcg_in[i]);
  for (int i = 0; i < points; ++i) tcgi[i] = std::exp(tcgi_in[i]);

  for (int i = 1; i <= points; ++i) {
    tcgg[i - 1] = one;
    tcggi[i - 1] = one;
  }

  // l_mcr_precfrac: rainfrac at level k equals the prognostic precipitation fraction
  if (l_mcr_precfrac) {
    for (int i = 1; i <= points; ++i) rainfrac[i - 1] = precfrac_k[i - 1];
  }

  for (int i = 1; i <= points; ++i) {
    agg_nofall[i - 1] = one;
    cry_nofall[i - 1] = one;
  }
  for (int i = 1; i <= points; ++i) rain_nofall[i - 1] = one;
  if (l_mcr_qgraup) {
    for (int i = 1; i <= points; ++i) graup_nofall[i - 1] = one;
  }
}

}  // namespace lfric::physics
