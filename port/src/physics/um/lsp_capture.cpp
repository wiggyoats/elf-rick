// lsp_capture (UM large_scale_precipitation/lsp_capture.f90).
// Ported: the moments of the ice PSD and the test for capture conditions. The capture itself is not
// ported: it throws if ice and rain meet below 0 C.
#include "physics/um/lsp_capture.hpp"

#include <stdexcept>
#include <vector>

#include "physics/fortran32.hpp"
#include "physics/um/lsp_moments.hpp"
#include "physics/um/modules/lsprec_mod.hpp"
#include "physics/um/modules/mphys_inputs_mod.hpp"

namespace lfric::physics {

using namespace lsprec_mod;

// lsp_capture
void lsp_capture(int points, float /*timestep*/, const float* qcf, const float* qrain, const float* /*qgraup*/,
                 const float* t, const float* cficei, const float* /*rainfrac*/, const float* /*rain_liq*/,
                 const float* rain_mix, const float* rain_ice, const float* /*rain_clear*/, const float* rho,
                 const float* /*rhor*/, float m0, const float* /*tcg*/, const float* /*tcgi*/, const float* /*corr*/,
                 const float* /*dhir*/, const float* ice_nofall, const float* /*rain_nofall*/, float /*lfrcp*/,
                 int /*ice_type*/, bool l_psd, float* /*ptransfer*/, float /*one_over_tsi*/,
                 const bool* /*l_use_agg_vt*/) {
  using mphys_inputs_mod::l_diff_icevt;
  std::vector<float> qcf_nofall(points), m_0(points), m_1(points), m_2(points), m_bi(points), m_bi_1(points),
      m_bi_di(points), m_bic_dic(points);

  for (int i = 1; i <= points; ++i) qcf_nofall[i - 1] = qcf[i - 1] * ice_nofall[i - 1];

  if (l_psd) {
    lsp_moments(points, rho, t, qcf_nofall.data(), cficei, zero, m_0.data());
    lsp_moments(points, rho, t, qcf_nofall.data(), cficei, one, m_1.data());
    lsp_moments(points, rho, t, qcf_nofall.data(), cficei, two, m_2.data());
    lsp_moments(points, rho, t, qcf_nofall.data(), cficei, lsprec_mod::bi, m_bi.data());
    lsp_moments(points, rho, t, qcf_nofall.data(), cficei, cx[83], m_bi_1.data());
    if (!l_diff_icevt) {
      lsp_moments(points, rho, t, qcf_nofall.data(), cficei, cx[82], m_bi_di.data());
    } else {
      lsp_moments(points, rho, t, qcf_nofall.data(), cficei, cx[182], m_bic_dic.data());
      lsp_moments(points, rho, t, qcf_nofall.data(), cficei, cx[82], m_bi_di.data());
    }
  }

  for (int i = 1; i <= points; ++i) {
    const int j = i - 1;
    if (qcf_nofall[j] > m0 && qrain[j] > zero && (rain_mix[j] + rain_ice[j]) > zero && t[j] < zerodegc)
      throw std::runtime_error("lsp_capture: capture of ice by rain not ported");
  }
}

}  // namespace lfric::physics
