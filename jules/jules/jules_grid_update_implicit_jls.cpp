// jules_grid_update_implicit (JULES jules/science/surface/jules_grid_update_implicit_jls.f90).
#include "physics/jules/jules_grid_update_implicit_jls.hpp"

#include "physics/jules/im_sf_pt2_jls.hpp"
#include "physics/jules/modules/theta_field_sizes_mod.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"

namespace lfric::physics {

void jules_grid_update_implicit(int land_pts, int nice_use, V1<int> surft_pts, int nsurft, V2<double> flandg,
                                V2<double> ice_fract, V3<double> ice_fract_ncat, double r_gamma,
                                V2<double> alpha1_sea, V3<double> alpha1_sice, V3<double> ashtf_prime,
                                V2<double> ashtf_prime_sea, V3<double> rhokh_sice, V2<double> rhokh_sea,
                                V2<double> ctctq1, V2<double> dqw1_1, V2<double> dtl1_1, bool l_correct,
                                V3<double> fqw_ice, V3<double> ftl_ice, V3<double> dtstar_sice,
                                V2<double> dtstar_sea, V2<double> fqw_1, V2<double> ftl_1, V2<double> e_sea,
                                V2<double> h_sea, V3<double> ice_fract_cat_use, LandState* LS) {
  const int ni = theta_field_sizes::t_i_length, nj = theta_field_sizes::t_j_length;
  const double cp = planet_constants_mod::cp;

  // Set up sea ice field depending on nice_use
  if (nice_use > 1) {
    // Use all categories fully in surface exchange
    for (int n = 1; n <= nice_use; ++n)
      for (int j = 1; j <= nj; ++j)
        for (int i = 1; i <= ni; ++i) ice_fract_cat_use(i, j, n) = ice_fract_ncat(i, j, n);
  } else {  // nice_use=1
    for (int j = 1; j <= nj; ++j)
      for (int i = 1; i <= ni; ++i) ice_fract_cat_use(i, j, 1) = ice_fract(i, j);
  }

  // im_sf_pt2 (the u/v-point arguments of the Fortran call are unused there)
  ImSfPt2Land lnd;
  ImSfPt2Land* pl = nullptr;
  if (LS) {
    lnd = ImSfPt2Land{LS->land_index, LS->surft_index, LS->frac_surft, LS->snow_surft, LS->alpha1,
                      LS->ashtf_prime_surft, LS->resft, LS->fracaero_s, LS->rhokh_surft, LS->dtstar_surft,
                      LS->fqw_surft, LS->epot_surft, LS->ftl_surft};
    pl = &lnd;
  }
  im_sf_pt2(land_pts, nsurft, surft_pts, flandg, nice_use, ice_fract, ice_fract_cat_use, r_gamma, alpha1_sea,
            alpha1_sice, ashtf_prime, ashtf_prime_sea, dtstar_sice, dtstar_sea, rhokh_sice, rhokh_sea, ctctq1, dqw1_1,
            dtl1_1, fqw_1, ftl_1, fqw_ice, ftl_ice, e_sea, h_sea, l_correct, pl);

  if (!l_correct) {
    // 6.1 Convert FTL to sensible heat flux in Watts per square metre.
    for (int j = 1; j <= nj; ++j)
      for (int i = 1; i <= ni; ++i) ftl_1(i, j) = ftl_1(i, j) * cp;
  }
}

}  // namespace lfric::physics
