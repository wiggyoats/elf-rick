// lsp_melting (UM large_scale_precipitation/lsp_melting.f90).
// Ported: the moments of the ice PSD and the selection of melting points (qcf*ice_nofall > m0 and
// t > 0 C). The melting itself is not ported: it throws if there is ice to melt.
#include "physics/um/lsp_melting.hpp"

#include <stdexcept>
#include <vector>

#include "physics/fortran32.hpp"
#include "physics/um/lsp_moments.hpp"
#include "physics/um/modules/lsprec_mod.hpp"
#include "physics/um/modules/mphys_inputs_mod.hpp"

namespace lfric::physics {

using namespace lsprec_mod;

// lsp_melting
void lsp_melting(int points, float /*timestep*/, float* /*q*/, const float* /*q_ice*/, float* /*qgraup*/, float* qcf,
                 const float* /*qcft*/, float* /*qrain*/, const float* /*qsl*/, float* t, const float* /*p*/,
                 const float* /*area_liq*/, const float* /*area_mix*/, const float* /*area_ice*/,
                 const float* /*area_clear*/, const float* cficei, const float* /*frac_ice_above*/,
                 float* /*rainfrac*/, float* /*rain_liq*/, float* /*rain_mix*/, float* /*rain_ice*/,
                 float* /*rain_clear*/, float* /*rain_new*/, float* /*cf*/, float* /*cff*/, const float* rho,
                 const float* /*rhor*/, float m0, const float* /*tcg*/, const float* /*tcgi*/,
                 const float* /*corr2*/, const float* /*rocor*/, const float* ice_nofall, float /*lfrcp*/,
                 int /*ice_type*/, bool l_psd, float* /*ptransfer*/, float /*one_over_tsi*/, float* /*cftransfer*/,
                 float* /*cfftransfer*/, float* /*rftransfer*/, const bool* /*l_use_agg_vt*/,
                 float* /*dqprec_ice*/, float* /*dqprec_mix*/, float* /*dqprec_new*/, const float* /*precfrac_k*/) {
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
      throw std::runtime_error("lsp_melting: melting of ice not ported");
  }
}

}  // namespace lfric::physics
