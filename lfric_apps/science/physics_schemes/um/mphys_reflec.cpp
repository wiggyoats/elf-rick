// mphys_reflec (UM large_scale_precipitation/mphys_reflec.f90), in single precision as real_lsprec. Not ported: the crystals (l_crystals).
#include "science/physics_schemes/um/mphys_reflec.hpp"

#include <cmath>
#include <stdexcept>
#include <vector>

#include "support/fortran.hpp"
#include "support/fortran32.hpp"
#include "science/physics_schemes/um/lsp_moments.hpp"
#include "science/physics_schemes/um/modules/lsprec_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_bypass_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"

namespace lfric::physics {

using namespace lsprec_mod;

void mphys_reflec(const int points, const float* rho, const float* t, const float* qgraup, const float* qcf, const float* qrain, const float* qcl,
                  const float* ndrop, const float* cfice, const float* cfliq, const float* cfrain, const float* cfgraup, const float* tcg,
                  float* dbz_tot) {
  using mphys_inputs_mod::l_mcr_qgraup;
  using mphys_inputs_mod::l_no_cf;
  using mphys_inputs_mod::l_psd;
  using mphys_inputs_mod::l_subgrid_graupel_frac;
  if (mphys_bypass_mod::l_crystals) throw std::runtime_error("mphys_reflec: l_crystals not ported");
  const float kgraup = kice / 0.93f, krain = kliq / 0.93f, kclw = kliq / 0.93f, kice_a = kice / 0.93f;
  const bool graupel_fraction = l_subgrid_graupel_frac && !l_no_cf;

  std::vector<float> one_over_cfice(points), ze_i(points, zero), mom4(points, zero);
  for (int j = 0; j < points; ++j) one_over_cfice[j] = l_no_cf ? one : cfice[j] > cf_lim ? one / cfice[j] : zero;
  if (l_psd) {
    lsp_moments(points, rho, t, qcf, one_over_cfice.data(), ref_mom, mom4.data());
    for (int j = 0; j < points; ++j)
      if (qcf[j] > mr_lim) ze_i[j] = l_no_cf ? mm6m3 * cx[90] * mom4[j] : cfice[j] * mm6m3 * cx[90] * mom4[j];
  } else {
    for (int j = 0; j < points; ++j)
      if (qcf[j] > mr_lim && one_over_cfice[j] != zero) {
        const float iwc = l_no_cf ? qcf[j] * rho[j] : qcf[j] * rho[j] * one_over_cfice[j];
        const float lamia = frpow((tcg[j] * constp[102]) / iwc, cx[95]);
        ze_i[j] = l_no_cf ? mm6m3 * kice_a * constp[105] * frpow(lamia, cx[98]) : mm6m3 * kice_a * cfice[j] * constp[105] * frpow(lamia, cx[98]);
      }
  }

  for (int j = 0; j < points; ++j) {
    dbz_tot[j] = ref_lim;
    float ze_g = zero, ze_r = zero, ze_l = zero;
    if (l_mcr_qgraup && qgraup[j] > mr_lim) {
      const float gwc = graupel_fraction ? qgraup[j] * rho[j] / cfgraup[j] : qgraup[j] * rho[j];
      const float lamg = frpow(constp[100] / gwc, cx[93]);
      ze_g = graupel_fraction ? cfgraup[j] * mm6m3 * kgraup * constp[103] * frpow(lamg, cx[96]) : mm6m3 * kgraup * constp[103] * frpow(lamg, cx[96]);
    }
    if (qrain[j] > mr_lim && cfrain[j] > cf_lim) {
      const float rwc = l_no_cf ? qrain[j] * rho[j] : qrain[j] * rho[j] / cfrain[j];
      const float lamr = frpow(constp[106] / rwc, cx[52]);
      ze_r = l_no_cf ? mm6m3 * krain * constp[107] * frpow(lamr, cx[92]) : cfrain[j] * mm6m3 * krain * constp[107] * frpow(lamr, cx[92]);
    }
    if (qcl[j] > mr_lim && ndrop[j] > nd_lim && cfliq[j] > cf_lim) {
      const float lwc = l_no_cf ? qcl[j] * rho[j] : qcl[j] * rho[j] / cfliq[j];
      ze_l = l_no_cf ? mm6m3 * kclw * (5.6f / ndrop[j]) * fipow(lwc * cx[91], 2) : cfliq[j] * mm6m3 * kclw * (5.6f / ndrop[j]) * fipow(lwc * cx[91], 2);
    }
    // (ze_g + ze_i + ze_i2 + ze_r + ze_l, without the crystals' ze_i2 = 0)
    const float ze_tot = ze_g + ze_i[j] + zero + ze_r + ze_l;
    if (ze_tot > ref_lim_lin) dbz_tot[j] = fmax2(ref_lim, ten * std::log10(ze_tot));
  }
}

}  // namespace lfric::physics
