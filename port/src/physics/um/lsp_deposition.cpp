// lsp_deposition (UM large_scale_precipitation/lsp_deposition.f90).
// Ported: the moments of the ice PSD and the selection of the points with ice that can deposit
// (qcf*ice_nofall > m0 and t < 0 C). The deposition/sublimation itself is not ported: it throws
// if such a point exists (it never does for warm cases).
#include "physics/um/lsp_deposition.hpp"

#include <stdexcept>
#include <vector>

#include "physics/fortran32.hpp"
#include "physics/um/lsp_moments.hpp"
#include "physics/um/modules/lsprec_mod.hpp"
#include "physics/um/modules/mphys_inputs_mod.hpp"

namespace lfric::physics {

using namespace lsprec_mod;

// lsp_deposition
void lsp_deposition(int points, float /*timestep*/, float* /*q*/, float* /*qcl*/, float* qcf, const float* /*qcft*/,
                    float* t, const float* /*p*/, const float* /*q_ice_1*/, const float* /*q_ice_2*/,
                    const float* /*area_ice_1*/, const float* /*area_ice_2*/, const float* /*esi*/,
                    const float* /*qs*/, const float* /*qsl*/, const float* /*area_mix*/, const float* /*cfliq*/,
                    const float* /*cfice*/, const float* cficei, const float* /*areamix_over_cfliq*/, float* /*cf*/,
                    float* /*cfl*/, float* /*cff*/, const float* rho, const float* /*tcg*/, const float* /*tcgi*/,
                    const float* /*corr2*/, const float* /*rocor*/, const float* /*lheat_correc_ice*/,
                    const float* ice_nofall, float /*lfrcp*/, float /*lsrcp*/, int /*ice_type*/, bool l_psd,
                    float* /*ptransfer*/, float* /*graut_psdep*/, float /*one_over_tsi*/, float* /*cftransfer*/,
                    float* /*cfltransfer*/, float* /*cfftransfer*/, const bool* /*l_use_agg_vt*/) {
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
    if (qcf_nofall[i - 1] > m0 && t[i - 1] < zerodegc)
      throw std::runtime_error("lsp_deposition: deposition/sublimation of ice not ported");
  }
}

}  // namespace lfric::physics
