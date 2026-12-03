// lsp_taper_ndrop (UM large_scale_precipitation/lsp_taper_ndrop.f90): cloud droplet number for the autoconversion.
#pragma once

namespace lfric::physics {

// lsp_taper_ndrop_mod: lsp_taper_ndrop. Only the CDNC taken from UKCA/GLOMAP (l_ukca_aie2 or
// l_glomap_clim_aie2, which LFRic sets for the UM microphysics) is ported. Arrays are (ni,1,nz).
void lsp_taper_ndrop(int ni, int nz, const double* ukca_cdnc, double* n_drop_tpr);

}  // namespace lfric::physics
