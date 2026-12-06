// sf_stom (JULES jules/science/surface/sf_stom_jls_mod.f90): stomatal conductance, photosynthesis and
// plant respiration of one plant functional type, with calc_photo_parameters (the Collatz branch).
//
// Same argument order as the Fortran, minus: co2_3d, co2_dim_len, co2_dim_row (l_co2_interactive throws),
// veg_state (l_red throws), t_home_gb, t_growth_gb (Farquhar only), dvi_cpft, rootc_cpft (crop tiles only),
// and dr_hook. faparv is read only for can_rad_mod == 4 (throws) and is not passed.
//
// Not ported (throws): can_rad_mod 1 and 4, photo_farquhar (for C3 types), stomata_model /= jacobs,
// l_o3_damage, l_trait_phys, l_sugar, l_red, l_bvoc_emis, l_leaf_n_resp_fix, l_crop, calc_electron_flux.
// ilayers etc as in the Fortran; fsun, fapar_sun, fapar_shd are (land_pts, ilayers).
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void sf_stom(int land_pts, V1<int> land_index, int veg_pts, V1<int> veg_index, int ft, double co2,
             bool l_co2_interactive, V1<double> fsmc, V1<double> ht, V1<double> ipar, V1<double> lai,
             V1<double> canht, V1<double> pstar, V1<double> q1, V1<double> ra, V1<double> tstar, V1<double> o3,
             int can_rad_mod, int ilayers, V1<double> psi_root_zone, V1<double> lwp_c, V1<double> gpp,
             V1<double> npp, V1<double> resp_p, V1<double> resp_l, V1<double> resp_r, V1<double> resp_w,
             V1<double> growth_sug, V1<double> f_nsc, V1<double> n_leaf, V1<double> n_root, V1<double> n_stem,
             V1<double> lai_bal, V1<double> gc, V2<double> fapar_sun, V2<double> fapar_shd, V2<double> fsun,
             V1<double> flux_o3, V1<double> fo3, V1<double> fapar_diag, V1<double> apar_diag, V1<double> isoprene,
             V1<double> terpene, V1<double> methanol, V1<double> acetone, V1<int> open_index, int& open_pts);

}  // namespace lfric::physics
