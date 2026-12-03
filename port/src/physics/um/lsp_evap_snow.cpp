// lsp_evap_snow (UM large_scale_precipitation/lsp_evap_snow.f90).
// Ported: the moments of the ice PSD and the test for snow above 0 C. The evaporation itself is
// not ported: it throws if there is snow to evaporate.
#include "physics/um/lsp_evap_snow.hpp"

#include <stdexcept>
#include <vector>

#include "physics/fortran32.hpp"
#include "physics/um/lsp_moments.hpp"
#include "physics/um/modules/lsprec_mod.hpp"
#include "physics/um/modules/mphys_inputs_mod.hpp"

namespace lfric::physics {

using namespace lsprec_mod;

// lsp_evap_snow
void lsp_evap_snow(int points, float /*timestep*/, float* /*q*/, const float* /*q_ice*/, float* qcf,
                   const float* /*qcft*/, float* t, const float* /*p*/, const float* /*esw*/, const float* /*qsl*/,
                   const float* /*area_ice*/, const float* cficei, float* /*cf*/, float* /*cff*/, const float* rho,
                   const float* /*tcg*/, const float* /*tcgi*/, const float* /*corr2*/, const float* /*rocor*/,
                   const float* ice_nofall, const float* /*lheat_correc_liq*/, float /*lsrcp*/, int /*ice_type*/,
                   bool l_psd, float* /*ptransfer*/, float /*one_over_tsi*/, float* /*cftransfer*/,
                   float* /*cfftransfer*/, const bool* /*l_use_agg_vt*/) {
  using mphys_inputs_mod::l_diff_icevt;
  std::vector<float> qcf_nofall(points), m_1(points), m_0p5_dip3(points), m_0p5_dicp3(points);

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

  for (int i = 1; i <= points; ++i) {
    if (qcf_nofall[i - 1] > m0 && t[i - 1] > zerodegc)
      throw std::runtime_error("lsp_evap_snow: evaporation of snow not ported");
  }
}

}  // namespace lfric::physics
