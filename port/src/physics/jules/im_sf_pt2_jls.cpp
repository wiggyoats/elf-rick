// im_sf_pt2 (JULES jules/science/surface/im_sf_pt2_jls.f90).
#include "physics/jules/im_sf_pt2_jls.hpp"

#include <stdexcept>
#include <vector>

#include "physics/jules/modules/jules_sea_seaice_mod.hpp"
#include "physics/jules/modules/theta_field_sizes_mod.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"
#include "physics/um/modules/water_constants_mod.hpp"

namespace lfric::physics {

void im_sf_pt2(int land_pts, int nsurft, V1<int> surft_pts, V2<double> flandg, int nice_use, V2<double> ice_fract,
               V3<double> ice_fract_cat, double r_gamma, V2<double> alpha1_sea, V3<double> alpha1_sice,
               V3<double> ashtf_prime, V2<double> ashtf_prime_sea, V3<double> dtstar_sice, V2<double> dtstar_sea,
               V3<double> rhokh1_sice, V2<double> rhokh1_sea, V2<double> ctctq1, V2<double> dqw1_1,
               V2<double> dtl1_1, V2<double> fqw_gb, V2<double> ftl_gb, V3<double> fqw_ice, V3<double> ftl_ice,
               V2<double> e_sea, V2<double> h_sea, bool l_correct) {
  using jules_sea_seaice_mod::beta_evap;
  using jules_sea_seaice_mod::l_use_dtstar_sea;
  using planet_constants_mod::cp;
  using planet_constants_mod::ls;
  using water_constants_mod::lc;
  (void)land_pts;
  (void)alpha1_sice;
  (void)ashtf_prime;
  (void)dtstar_sice;
  (void)fqw_ice;
  (void)ftl_ice;
  const int ni = theta_field_sizes::t_i_length, nj = theta_field_sizes::t_j_length;
  for (int n = 1; n <= nsurft; ++n)
    if (surft_pts(n) > 0) throw std::runtime_error("im_sf_pt2: land tiles not ported");

  // (epot_calc is initialised for the land points: none)
  if (!l_correct) {
    // Initialise APART and BPART to zero (apart(i,j,1:2), bpart(i,j,1:2))
    std::vector<double> apart1(ni * nj), apart2(ni * nj), bpart1(ni * nj), bpart2(ni * nj), recip(ni * nj),
        ftl_land(ni * nj), fqw_land(ni * nj), ftl_sice(ni * nj), fqw_sice(ni * nj);
    auto ix = [&](int i, int j) { return (i - 1) + (j - 1) * ni; };
    for (int j = 1; j <= nj; ++j)
      for (int i = 1; i <= ni; ++i) {
        apart1[ix(i, j)] = 0.0;
        apart2[ix(i, j)] = 0.0;
        bpart1[ix(i, j)] = 0.0;
        bpart2[ix(i, j)] = 0.0;
        ftl_land[ix(i, j)] = 0.0;
        fqw_land[ix(i, j)] = 0.0;
        ftl_sice[ix(i, j)] = 0.0;
        fqw_sice[ix(i, j)] = 0.0;
      }

    // Land tiles: none (surft_pts = 0)

    // Sea points
    std::vector<double> rhokpm_sea(ni * nj, 0.0);
    for (int j = 1; j <= nj; ++j)
      for (int i = 1; i <= ni; ++i) {
        if (flandg(i, j) < 1.0) {
          if (l_use_dtstar_sea) {
            if (nice_use > 1) {
              // Include leads.
              rhokpm_sea[ix(i, j)] =
                  rhokh1_sea(i, j) / (ashtf_prime_sea(i, j) + rhokh1_sea(i, j) * (ls * alpha1_sea(i, j) * beta_evap + cp));
              apart1[ix(i, j)] = apart1[ix(i, j)] - r_gamma * (1.0 - flandg(i, j)) * (1.0 - ice_fract(i, j)) *
                                                        rhokpm_sea[ix(i, j)] *
                                                        (lc * beta_evap * rhokh1_sea(i, j) * alpha1_sea(i, j) +
                                                         ashtf_prime_sea(i, j));
              apart2[ix(i, j)] = apart2[ix(i, j)] + r_gamma * (1.0 - flandg(i, j)) * (1.0 - ice_fract(i, j)) *
                                                        rhokpm_sea[ix(i, j)] * lc * beta_evap * rhokh1_sea(i, j);
              bpart1[ix(i, j)] = bpart1[ix(i, j)] + r_gamma * (1.0 - flandg(i, j)) * (1.0 - ice_fract(i, j)) *
                                                        beta_evap * rhokpm_sea[ix(i, j)] * cp * rhokh1_sea(i, j) *
                                                        alpha1_sea(i, j);
              bpart2[ix(i, j)] = bpart2[ix(i, j)] - r_gamma * (1.0 - flandg(i, j)) * (1.0 - ice_fract(i, j)) *
                                                        beta_evap * rhokpm_sea[ix(i, j)] *
                                                        (cp * rhokh1_sea(i, j) + ashtf_prime_sea(i, j));
            } else {
              // Do not include leads - use original scheme.
              rhokpm_sea[ix(i, j)] = rhokh1_sice(i, j, 1) /
                                     (ashtf_prime_sea(i, j) + rhokh1_sice(i, j, 1) * (ls * alpha1_sea(i, j) * beta_evap + cp));
              apart1[ix(i, j)] = apart1[ix(i, j)] - r_gamma * (1.0 - flandg(i, j)) * (1.0 - ice_fract(i, j)) *
                                                        rhokpm_sea[ix(i, j)] *
                                                        (lc * beta_evap * rhokh1_sice(i, j, 1) * alpha1_sea(i, j) +
                                                         ashtf_prime_sea(i, j));
              apart2[ix(i, j)] = apart2[ix(i, j)] + r_gamma * (1.0 - flandg(i, j)) * (1.0 - ice_fract(i, j)) *
                                                        rhokpm_sea[ix(i, j)] * lc * beta_evap * rhokh1_sice(i, j, 1);
              bpart1[ix(i, j)] = bpart1[ix(i, j)] + r_gamma * (1.0 - flandg(i, j)) * (1.0 - ice_fract(i, j)) *
                                                        beta_evap * rhokpm_sea[ix(i, j)] * cp * rhokh1_sice(i, j, 1) *
                                                        alpha1_sea(i, j);
              bpart2[ix(i, j)] = bpart2[ix(i, j)] - r_gamma * (1.0 - flandg(i, j)) * (1.0 - ice_fract(i, j)) *
                                                        beta_evap * rhokpm_sea[ix(i, j)] *
                                                        (cp * rhokh1_sice(i, j, 1) + ashtf_prime_sea(i, j));
            }
          } else {
            if (nice_use > 1) {
              // Include leads.
              apart1[ix(i, j)] = flandg(i, j) * apart1[ix(i, j)] -
                                 r_gamma * (1.0 - flandg(i, j)) * rhokh1_sea(i, j) * (1.0 - ice_fract(i, j));
              apart2[ix(i, j)] = flandg(i, j) * apart2[ix(i, j)];
              bpart1[ix(i, j)] = flandg(i, j) * bpart1[ix(i, j)];
              bpart2[ix(i, j)] = flandg(i, j) * bpart2[ix(i, j)] -
                                 r_gamma * (1.0 - flandg(i, j)) * rhokh1_sea(i, j) * (1.0 - ice_fract(i, j));
            } else {
              // Do not include leads - use original scheme.
              apart1[ix(i, j)] = flandg(i, j) * apart1[ix(i, j)] -
                                 r_gamma * (1.0 - flandg(i, j)) * rhokh1_sice(i, j, 1) * (1.0 - ice_fract(i, j));
              apart2[ix(i, j)] = flandg(i, j) * apart2[ix(i, j)];
              bpart1[ix(i, j)] = flandg(i, j) * bpart1[ix(i, j)];
              bpart2[ix(i, j)] = flandg(i, j) * bpart2[ix(i, j)] -
                                 r_gamma * (1.0 - flandg(i, j)) * rhokh1_sice(i, j, 1) * (1.0 - ice_fract(i, j));
            }
          }
        }
      }

    // Seaice points
    for (int n = 1; n <= nice_use; ++n)
      for (int j = 1; j <= nj; ++j)
        for (int i = 1; i <= ni; ++i)
          if (flandg(i, j) < 1.0 && ice_fract_cat(i, j, n) > 0.0)
            throw std::runtime_error("im_sf_pt2: sea ice not ported");

    // Land tiles (e_epot_surft): none

    // Calculate grid-box fluxes of heat and moisture
    for (int j = 1; j <= nj; ++j)
      for (int i = 1; i <= ni; ++i) {
        const int k = ix(i, j);
        recip[k] = (1.0 + ctctq1(i, j) * apart1[k]) * (1.0 + ctctq1(i, j) * bpart2[k]) -
                   ctctq1(i, j) * apart2[k] * ctctq1(i, j) * bpart1[k];

        const double ftl_old = ftl_gb(i, j);

        ftl_gb(i, j) = ((1.0 + ctctq1(i, j) * bpart2[k]) * (ftl_old + apart1[k] * dtl1_1(i, j) + apart2[k] * dqw1_1(i, j)) -
                        ctctq1(i, j) * apart2[k] *
                            (fqw_gb(i, j) + bpart1[k] * dtl1_1(i, j) + bpart2[k] * dqw1_1(i, j))) /
                       recip[k];

        fqw_gb(i, j) = ((1.0 + ctctq1(i, j) * apart1[k]) *
                            (fqw_gb(i, j) + bpart1[k] * dtl1_1(i, j) + bpart2[k] * dqw1_1(i, j)) -
                        ctctq1(i, j) * bpart1[k] * (ftl_old + apart1[k] * dtl1_1(i, j) + apart2[k] * dqw1_1(i, j))) /
                       recip[k];
      }

    // Make implicit correction to tile fluxes: land tiles (none), sea ice category fluxes (none)

    // Sea points  (= GBM - land fluxes - sea ice fluxes)
    for (int j = 1; j <= nj; ++j)
      for (int i = 1; i <= ni; ++i) {
        const int k = ix(i, j);
        h_sea(i, j) = 0.0;
        e_sea(i, j) = 0.0;

        if (flandg(i, j) < 1.0 && (1.0 - ice_fract(i, j)) != 0.0) {
          h_sea(i, j) = ((ftl_gb(i, j) - ftl_land[k] * flandg(i, j)) / (1.0 - flandg(i, j)) -
                         ftl_sice[k] * ice_fract(i, j)) /
                        (1.0 - ice_fract(i, j));

          e_sea(i, j) = ((fqw_gb(i, j) - fqw_land[k] * flandg(i, j)) / (1.0 - flandg(i, j)) -
                         fqw_sice[k] * ice_fract(i, j)) /
                        (1.0 - ice_fract(i, j));

          if (l_use_dtstar_sea) {
            if (nice_use > 1) {
              dtstar_sea(i, j) = dtstar_sea(i, j) +
                                 r_gamma *
                                     (cp * rhokh1_sea(i, j) * (dtl1_1(i, j) - ctctq1(i, j) * ftl_gb(i, j)) +
                                      lc * rhokh1_sea(i, j) * (dqw1_1(i, j) - ctctq1(i, j) * fqw_gb(i, j))) /
                                     (rhokh1_sea(i, j) * (cp + lc * alpha1_sea(i, j)) + ashtf_prime_sea(i, j));
            } else {
              dtstar_sea(i, j) = dtstar_sea(i, j) +
                                 r_gamma *
                                     (cp * rhokh1_sice(i, j, 1) * (dtl1_1(i, j) - ctctq1(i, j) * ftl_gb(i, j)) +
                                      lc * rhokh1_sice(i, j, 1) * (dqw1_1(i, j) - ctctq1(i, j) * fqw_gb(i, j))) /
                                     (rhokh1_sice(i, j, 1) * (cp + lc * alpha1_sea(i, j)) + ashtf_prime_sea(i, j));
            }
          }
        }
      }
  }
  // l_correct: nothing to do in im_sf_pt2
}

}  // namespace lfric::physics
