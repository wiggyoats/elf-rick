// lsp_riming (UM large_scale_precipitation/lsp_riming.f90).
// Ported: the moments of the ice PSD and the test for riming conditions. The riming itself is not
// ported: it throws if the conditions are met (ice with liquid cloud below 0 C).
#include "physics/um/lsp_riming.hpp"

#include <stdexcept>
#include <vector>

#include "physics/fortran32.hpp"
#include "physics/um/lsp_moments.hpp"
#include "physics/um/modules/lsprec_mod.hpp"
#include "physics/um/modules/mphys_inputs_mod.hpp"
#include "physics/um/modules/science_fixes_mod.hpp"

namespace lfric::physics {

using namespace lsprec_mod;

// lsp_riming
void lsp_riming(int points, float /*timestep*/, float* qcl, float* qcf, float* t, const float* /*area_liq*/,
                const float* area_mix, const float* cfliq, const float* cficei, const float* rho, float m0,
                const float* /*tcg*/, const float* /*tcgi*/, const float* /*corr*/, const float* ice_nofall,
                float /*lfrcp*/, int /*ice_type*/, bool l_psd, float* /*ptransfer*/, float /*one_over_tsi*/,
                const bool* /*l_use_agg_vt*/) {
  using mphys_inputs_mod::l_diff_icevt;
  constexpr float cloud_tol_riming = 0.001f;
  std::vector<float> qcf_nofall(points), m_2_di(points), m_2_dic(points);
  const float qcl_min_threshold = cloud_tol_riming * qclmin_rime;
  const float rime_expn_agg = cx[81] + area_ratio_expn;
  const float rime_expn_cry = cx[181] + area_ratio_expn;

  for (int i = 1; i <= points; ++i) qcf_nofall[i - 1] = qcf[i - 1] * ice_nofall[i - 1];

  if (l_psd) {
    if (!l_diff_icevt) {
      lsp_moments(points, rho, t, qcf_nofall.data(), cficei, rime_expn_agg, m_2_di.data());
    } else {
      lsp_moments(points, rho, t, qcf_nofall.data(), cficei, rime_expn_cry, m_2_dic.data());
      lsp_moments(points, rho, t, qcf_nofall.data(), cficei, rime_expn_agg, m_2_di.data());
    }
  }

  for (int i = 1; i <= points; ++i) {
    const int j = i - 1;
    bool l_riming_conditions_met = false;
    if (science_fixes_mod::l_fix_riming && qcf_nofall[j] > m0 && qcl[j] > qcl_min_threshold && t[j] < zerodegc &&
        area_mix[j] > cloud_tol_riming && cfliq[j] > cloud_tol_riming) {
      l_riming_conditions_met = true;
    } else if (qcf_nofall[j] > m0 && qcl[j] > 0.0 && t[j] < zerodegc && area_mix[j] > 0.0 && cfliq[j] > 0.0) {
      l_riming_conditions_met = true;
    }
    if (l_riming_conditions_met) throw std::runtime_error("lsp_riming: riming of ice not ported");
  }
}

}  // namespace lfric::physics
