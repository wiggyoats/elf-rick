// sice_htf (JULES jules/science/surface/sice_htf_jls.f90): sea-ice surface layer temperature update.
// Ported for ice-free columns (ice fraction > 0 throws); coupled ocean points throw.
#pragma once

#include "physics/jules/sf_diags_mod.hpp"
#include "physics/um/farray.hpp"

namespace lfric::physics {

void sice_htf(V2<double> flandg, int nice, V3<double> di_ncat, V2<double> ice_fraction, V3<double> ice_fract_ncat,
              V3<double> surf_ht_flux_sice_ncat, V2<double> sstfrz, V2<int> ocn_cpl_point, V3<double> ti,
              strnewsfdiag& sf_diag, V2<double> ti_gb, V3<double> sea_ice_htf);

}  // namespace lfric::physics
