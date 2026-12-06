// sparm (jules/science/vegetation/sparm_jls_mod.f90) with pft_sparm (pft_sparm_jls_mod.f90) and
// nvg_sparm (nvg_sparm_jls_mod.f90).
//
// sparm Fortran arguments (dr_hook omitted), all kept in order:
//   land_pts, nsurft, surft_pts(ntype), surft_index(land_pts,ntype), frac_surft(land_pts,ntype),
//   canht_pft(land_pts,npft), lai_pft(land_pts,npft), z0m_soil_gb(land_pts),
//   catch_snow_surft(land_pts,nsurft) OUT, catch_surft(land_pts,nsurft) OUT, z0_surft(land_pts,nsurft) OUT,
//   z0h_bare_surft(land_pts,nsurft) OUT, ztm_gb(land_pts)
// Module state needed (inited by the caller): jules_surface_types_mod, jules_vegetation_mod::init,
// jules_snow_mod::init_canopy_snow, jules_surface_mod::init_tiles, pftparm::init, nvegparm::init.
// Side effect: sets dust_parameters_mod::z0_soil (nvg_sparm).
// Not ported (throw): l_aggregate, l_rp2, l_moruses (fixed false), l_vegdrag_pft (can_drag_z0).
// pft_sparm / nvg_sparm are exposed too (pft_sparm: the Fortran per-tile column arguments).
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void sparm(int land_pts, int nsurft, V1<int> surft_pts, V2<int> surft_index, V2<double> frac_surft,
           V2<double> canht_pft, V2<double> lai_pft, V1<double> z0m_soil_gb, V2<double> catch_snow_surft,
           V2<double> catch_surft, V2<double> z0_surft, V2<double> z0h_bare_surft, V1<double> ztm_gb);

void pft_sparm(int land_pts, int ipft, int surft_pts, V1<int> surft_index, V1<double> canht, V1<double> lai,
               V1<double> catch_, V1<double> z0);

void nvg_sparm(int land_pts, V1<int> surft_pts, V2<int> surft_index, V1<double> z0m_soil_gb, V1<double> ztm_gb,
               V2<double> catch_t, V2<double> z0_t);

}  // namespace lfric::physics
