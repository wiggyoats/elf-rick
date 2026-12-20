// lsp_deposition (UM large_scale_precipitation/lsp_deposition.f90).
// Ported with the generic ice PSD (l_psd); the older intercept-based distribution is not ported.
#include "support/scratch_alloc.hpp"
#include "science/physics_schemes/um/lsp_deposition.hpp"

#include <stdexcept>
#include <vector>

#include "support/fortran32.hpp"
#include "science/physics_schemes/um/lsp_moments.hpp"
#include "science/physics_schemes/um/modules/lsprec_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/science_fixes_mod.hpp"
#include "science/physics_schemes/um/modules/free_tracers_inputs_mod.hpp"

namespace lfric::physics {

using namespace lsprec_mod;

// lsp_deposition
void lsp_deposition(int points, float timestep, float* q, float* qcl, float* qcf, const float* qcft, float* t,
                    const float* p, const float* q_ice_1, const float* q_ice_2, const float* area_ice_1,
                    const float* area_ice_2, const float* esi, const float* qs, const float* qsl,
                    const float* area_mix, const float* cfliq, const float* cfice, const float* cficei,
                    const float* areamix_over_cfliq, float* cf, float* cfl, float* cff, const float* rho,
                    const float* tcg, const float* /*tcgi*/, const float* corr2, const float* rocor,
                    const float* lheat_correc_ice, const float* ice_nofall, float lfrcp, float lsrcp, int ice_type,
                    bool l_psd, float* ptransfer, float* graut_psdep, float one_over_tsi, float* cftransfer,
                    float* cfltransfer, float* cfftransfer, const bool* l_use_agg_vt) {
  using mphys_inputs_mod::l_diff_icevt;
  if (free_tracers_inputs_mod::l_wtrac) throw std::runtime_error("lsp_deposition: l_wtrac not ported");
  svec<float> qcf_nofall(points), m_1(points), m_0p5_dip3(points), m_0p5_dicp3(points);
  svec<float> tempw_dep(points), tempw_sub(points), dqi_dep(points), dqi_sub(points);
  svec<int> ix(points + 1);
  (void)ice_type; (void)tcg;
  float aplusb, dqi, dqil, cfltemp, deltacf, deltacfl;

  for (int i = 1; i <= points; ++i) qcf_nofall[i - 1] = qcf[i - 1] * ice_nofall[i - 1];

  if (l_psd) {
    lsp_moments(points, rho, t, qcf_nofall.data(), cficei, cx[84], m_1.data());
    if (!l_diff_icevt) {
      lsp_moments(points, rho, t, qcf_nofall.data(), cficei, cx[85], m_0p5_dip3.data());
    } else {
      lsp_moments(points, rho, t, qcf_nofall.data(), cficei, cx[185], m_0p5_dicp3.data());
      lsp_moments(points, rho, t, qcf_nofall.data(), cficei, cx[85], m_0p5_dip3.data());
    }
  }

  int npts = 0;
  for (int i = 1; i <= points; ++i) {
    if (qcf_nofall[i - 1] > m0 && t[i - 1] < zerodegc) {
      npts = npts + 1;
      ix[npts] = i;
    }
  }

  for (int c = 1; c <= npts; ++c) {
    const int j = ix[c] - 1;
    aplusb = (apb1 - apb2 * t[j]) * esi[j];
    aplusb = aplusb + ((fipow(t[j], 3) * p[j]) * apb3);
    tempw_dep[j] = ((qsl[j] * area_mix[j]) + (fmin2(q_ice_1[j], qsl[j]) * area_ice_1[j])) -
                   (qs[j] * (area_mix[j] + area_ice_1[j]));
    tempw_sub[j] = (q_ice_2[j] - qs[j]) * area_ice_2[j];
    if (l_psd) {
      if (!l_diff_icevt) {
        dqi = ((((constp[83] * fipow(t[j], 2)) * esi[j]) *
                ((constp[84] * m_1[j]) * corr2[j] + (constp[85] * rocor[j]) * m_0p5_dip3[j])) /
               ((qs[j] * aplusb) * rho[j]));
      } else if (l_use_agg_vt[j]) {
        dqi = ((((constp[83] * fipow(t[j], 2)) * esi[j]) *
                ((constp[84] * m_1[j]) * corr2[j] + (constp[85] * rocor[j]) * m_0p5_dip3[j])) /
               ((qs[j] * aplusb) * rho[j]));
      } else {
        dqi = ((((constp[83] * fipow(t[j], 2)) * esi[j]) *
                ((constp[84] * m_1[j]) * corr2[j] + (constp[185] * rocor[j]) * m_0p5_dicp3[j])) /
               ((qs[j] * aplusb) * rho[j]));
      }
    } else {
      throw std::runtime_error("lsp_deposition: .not. l_psd not ported");
    }
    dqi_dep[j] = dqi * tempw_dep[j];
    dqi_sub[j] = dqi * tempw_sub[j];
  }

  for (int c = 1; c <= npts; ++c) {
    const int j = ix[c] - 1;
    if (dqi_dep[j] > zero) {
      dqi_dep[j] = 0.9f * dqi_dep[j];
      tempw_dep[j] = tempw_dep[j] * lheat_correc_ice[j];
      if (cfliq[j] > zero) {
        tempw_dep[j] = (tempw_dep[j] + qcl[j] * areamix_over_cfliq[j]) +
                       fmax2((q_ice_1[j] - qsl[j]), zero) * area_ice_1[j];
      }
      dqi_dep[j] = fmin2(dqi_dep[j] * timestep, tempw_dep[j]);
    }
  }

  for (int c = 1; c <= npts; ++c) {
    const int j = ix[c] - 1;
    if (dqi_sub[j] < zero) {
      dqi_sub[j] = fmax2(fmax2(dqi_sub[j] * timestep, tempw_sub[j] * lheat_correc_ice[j]),
                         -((qcf[j] * area_ice_2[j]) * cficei[j]));
      if (mphys_inputs_mod::l_proc_fluxes) dqi_sub[j] = fmax2(dqi_sub[j], -qcf[j]);
      deltacf = area_ice_2[j] *
                (std::sqrt(fmax2(one + (dqi_sub[j] * cfice[j]) / (qcft[j] * area_ice_2[j]), zero)) - one);
      if (std::fabs(dqi_sub[j] + qcft[j]) < 1.0e-16f && std::fabs(cfice[j] - area_ice_2[j]) < 1.0e-12f) {
        deltacf = -area_ice_2[j];
      }
      cff[j] = cff[j] + deltacf;
      cf[j] = cf[j] + deltacf;
      cftransfer[j] = cftransfer[j] + deltacf * one_over_tsi;
      cfftransfer[j] = cfftransfer[j] + deltacf * one_over_tsi;
    }
  }

  for (int c = 1; c <= npts; ++c) {
    const int j = ix[c] - 1;
    if (cfliq[j] > zero && area_mix[j] > zero && qcl[j] > zero) {
      dqil = fmax2(fmin2((dqi_dep[j] * area_mix[j]) / (area_mix[j] + area_ice_1[j]),
                         qcl[j] * areamix_over_cfliq[j]),
                   zero);
      cfltemp = cfl[j] * std::sqrt(fmax2(one - dqil / qcl[j], zero));
      cfltemp = (half * fmax2(area_mix[j] - (cfl[j] - cfltemp), zero)) / (area_mix[j] + area_ice_1[j]) +
                (half * area_mix[j]) / (area_mix[j] + area_ice_1[j]);
      dqil = fmax2(fmin2(dqi_dep[j] * cfltemp, qcl[j] * areamix_over_cfliq[j]), zero);
      deltacfl = cfl[j];
      cfl[j] = cfl[j] * std::sqrt(fmax2(one - dqil / qcl[j], zero));
      cfltransfer[j] = cfltransfer[j] + (cfl[j] - deltacfl) * one_over_tsi;
    } else {
      dqil = zero;
    }
    qcf[j] = (qcf[j] + dqi_dep[j]) + dqi_sub[j];
    qcl[j] = qcl[j] - dqil;
    t[j] = t[j] + lfrcp * dqil;
    dqi = (dqi_dep[j] + dqi_sub[j]) - dqil;
    q[j] = q[j] - dqi;
    t[j] = t[j] + lsrcp * dqi;
    ptransfer[j] = ptransfer[j] + (dqi_dep[j] + dqi_sub[j]) * one_over_tsi;
    if (science_fixes_mod::l_fix_gr_autoc) {
      graut_psdep[j] = fmax2(dqi_dep[j], zero) * one_over_tsi;
    } else {
      graut_psdep[j] = (dqi_dep[j] + dqi_sub[j]) * one_over_tsi;
    }
  }
}

}  // namespace lfric::physics
