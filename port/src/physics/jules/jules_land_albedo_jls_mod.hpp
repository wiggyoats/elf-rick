// jules_land_albedo_mod (JULES)
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

// The spectral-albedo, embedded-snow configuration (l_spec_albedo, l_embedded_snow; with l_albedo_obs the observed
// albedos albobs_vis_gb / albobs_nir_gb scale the surface albedos and albobs_scaling_surft(land_pts,ntype,2) is
// set); the other options throw. Arrays follow the Fortran declarations (column-major, 1-based).
void jules_land_albedo(int pfield, int land_pts, int nsurft, V1<int> land_index, V1<int> surft_pts,
                       V2<int> surft_index, V2<double> albsoil_soilt, V1<double> cosz_gb, V1<double> soot_gb,
                       V1<double> ho2r2_orog_gb, V2<double> lai_pft, V2<double> canht_pft, V2<double> rgrain_surft,
                       V2<double> snow_surft, V2<double> frac_surft, V3<double> alb_surft, V2<double> land_albedo_ij,
                       V2<double> snowdep_surft, V1<double> albwl_gb, V1<double> albrd_gb, V1<double> hwr_gb,
                       V1<bool> l_lice_point, V2<double> snowdepth_surft, V2<double> rho_snow_grnd_surft,
                       V1<double> albobs_vis_gb, V1<double> albobs_nir_gb, V3<double> albobs_scaling_surft);

}  // namespace lfric::physics
