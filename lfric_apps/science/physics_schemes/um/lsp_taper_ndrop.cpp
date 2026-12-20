// lsp_taper_ndrop (UM large_scale_precipitation/lsp_taper_ndrop.f90).
// Ported: .not. l_droplet_tpr with l_ukca_aie2 / l_glomap_clim_aie2 (the LFRic settings for the UM
// microphysics), where n_drop_tpr is the CDNC from UKCA/GLOMAP.
#include "science/physics_schemes/um/lsp_taper_ndrop.hpp"

#include <stdexcept>

#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"

namespace lfric::physics {

// lsp_taper_ndrop
void lsp_taper_ndrop(int ni, int nz, const double* ukca_cdnc, double* n_drop_tpr) {
  using namespace mphys_inputs_mod;
  constexpr bool l_ukca_aie2 = true, l_glomap_clim_aie2 = true;  // um_physics_init_mod (UM microphysics)
  if (l_droplet_tpr) throw std::runtime_error("lsp_taper_ndrop: l_droplet_tpr not ported");
  if (l_autoconv_murk) throw std::runtime_error("lsp_taper_ndrop: l_autoconv_murk not ported");
  if (l_mcr_arcl) throw std::runtime_error("lsp_taper_ndrop: l_mcr_arcl not ported");
  if (!(l_use_sulphate_autoconv || l_ukca_aie2 || l_glomap_clim_aie2))
    throw std::runtime_error("lsp_taper_ndrop: fixed droplet numbers not ported");
  for (int k = 1; k <= nz; ++k)
    for (int i = 1; i <= ni; ++i) n_drop_tpr[(i - 1) + std::size_t(ni) * (k - 1)] = ukca_cdnc[(i - 1) + std::size_t(ni) * (k - 1)];
}

}  // namespace lfric::physics
