// jules_griddiag_sf_implicit (JULES jules/science/surface/jules_griddiag_sf_implicit_jls.f90).
#include "physics/jules/jules_griddiag_sf_implicit_jls.hpp"

#include <stdexcept>
#include <vector>

#include "physics/fortran.hpp"
#include "physics/jules/modules/csigma_mod.hpp"
#include "physics/jules/modules/jules_sea_seaice_mod.hpp"
#include "physics/jules/modules/theta_field_sizes_mod.hpp"
#include "physics/jules/screen_tq_jls.hpp"
#include "physics/um/modules/gen_phys_inputs_mod.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"
#include "physics/um/modules/rad_input_mod.hpp"

namespace lfric::physics {

void jules_griddiag_sf_implicit(int land_pts, int nsurft, int nice_use, V2<double> flandg, V2<double> ice_fract,
                                V3<double> ice_fract_cat_use, V2<double> qw_1, V2<double> tl_1, V2<double> rhokh,
                                V2<double> z1, V2<double> z0hssi, V2<double> z0mssi, V2<double> chr1p5m_sice,
                                V2<double> ctctq1, V2<double> dqw1_1, V2<double> dtl1_1, bool l_correct,
                                V3<double> tstar_sice_cat, V2<double> tstar_ssi, V2<double> tstar_sea,
                                V2<double> fqw_1, V2<double> surf_ht_flux_land, V2<double> surf_ht_flux_sice_sm,
                                V2<double> ei_land, V2<double> ei_sice_sm, V2<double> tstar_land,
                                V2<double> ftl_1, V2<double> olr, V2<double> tscrndcl_ssi, V2<double> tstbtrans,
                                strnewsfdiag& sf_diag, V2<double> surf_ht_flux, V2<double> tstar, V2<double> ei,
                                V2<double> rhokh_mix, V2<double> pstar, V2<double> rho1, V2<double> f3_at_p, V2<double> ustargbm,
                                V2<double> tstar_ssi_old, ScreenTqLand* L, V2<double> emis_surft) {
  using csigma::sbcon;
  using planet_constants_mod::cp;
  const int ni = theta_field_sizes::t_i_length, nj = theta_field_sizes::t_j_length;

  // GBM diagnostic calculations
  if (!l_correct) {
    std::vector<double> tstar_rad4(ni * nj);
    A2<double> qim_1(1, ni, 1, nj);
    V2<double> qim_1v = qim_1;
    A2<double> tim_1(1, ni, 1, nj);
    auto ix = [&](int i, int j) { return (i - 1) + (j - 1) * ni; };
    for (int j = 1; j <= nj; ++j)
      for (int i = 1; i <= ni; ++i) {
        qim_1(i, j) = qw_1(i, j) + dqw1_1(i, j) - ctctq1(i, j) * fqw_1(i, j);
        tim_1(i, j) = tl_1(i, j) + dtl1_1(i, j) - ctctq1(i, j) * ftl_1(i, j) / cp;
      }

    for (int j = 1; j <= nj; ++j)
      for (int i = 1; i <= ni; ++i) {
        tstar(i, j) = flandg(i, j) * tstar_land(i, j) + (1.0 - flandg(i, j)) * tstar_ssi(i, j);
        ei(i, j) = flandg(i, j) * ei_land(i, j) + (1.0 - flandg(i, j)) * ei_sice_sm(i, j);
        surf_ht_flux(i, j) =
            flandg(i, j) * surf_ht_flux_land(i, j) + (1.0 - flandg(i, j)) * surf_ht_flux_sice_sm(i, j);
        rhokh_mix(i, j) = rhokh(i, j);
      }

    // TOA outward LW radiation after boundary layer
    for (int j = 1; j <= nj; ++j)
      for (int i = 1; i <= ni; ++i) tstar_rad4[ix(i, j)] = 0.0;

    for (int j = 1; j <= nj; ++j)
      for (int i = 1; i <= ni; ++i) {
        // The contribution from the sea is removed in UM imp_solver to keep it consistent with
        // the UM radiation scheme (see olr comment there)
        tstar_rad4[ix(i, j)] = tstar_rad4[ix(i, j)] + (1.0 - flandg(i, j)) * (1.0 - ice_fract(i, j)) *
                                                          jules_sea_seaice_mod::emis_sea *
                                                          fipow(tstar_sea(i, j), 4);
        // (the Fortran writes tstar_sea(i,j)**4 with an integer exponent)
        for (int n = 1; n <= nice_use; ++n)
          tstar_rad4[ix(i, j)] = tstar_rad4[ix(i, j)] + (1.0 - flandg(i, j)) * ice_fract_cat_use(i, j, n) *
                                                            jules_sea_seaice_mod::emis_sice *
                                                            fipow(tstar_sice_cat(i, j, n), 4);
      }
    // land tiles (l_dolr_land_black is .false.)
    if (land_pts > 0) {
      for (int n = 1; n <= nsurft; ++n)
        for (int k = 1; k <= L->surft_pts(n); ++k) {
          const int l = L->surft_index(k, n);
          const int j = (L->land_index(l) - 1) / ni + 1;
          const int i = L->land_index(l) - (j - 1) * ni;
          tstar_rad4[ix(i, j)] = tstar_rad4[ix(i, j)] + flandg(i, j) * L->tile_frac(l, n) * emis_surft(l, n) *
                                                            fipow(L->tstar_surft(l, n), 4);
        }
    }

    for (int j = 1; j <= nj; ++j)
      for (int i = 1; i <= ni; ++i) olr(i, j) = olr(i, j) + sbcon * tstar_rad4[ix(i, j)];

    // Specific humidity and temperature at 1.5 metres.
    screen_tq(land_pts, nsurft, flandg, sf_diag, chr1p5m_sice, pstar, V2<double>(qim_1v), tim_1, tstar_ssi, z0hssi,
              z0mssi, z1, tstar_ssi_old, rad_input_mod::co2_mmr, f3_at_p, ustargbm, rho1, tscrndcl_ssi, tstbtrans,
              gen_phys_inputs_mod::l_mr_physics, L);

    // 9. Surface latent heat flux: sf_diag%slh is .false. (not requested)

    // Rescale FTL_1 as it should be used to update the botom row of the discrete equation handled
    // by the new BL solver at the next (2nd) stage of the scheme.
    for (int j = 1; j <= nj; ++j)
      for (int i = 1; i <= ni; ++i) ftl_1(i, j) = ftl_1(i, j) / cp;
  } else {
    // L_correct = true: 2nd stage of the scheme
    // Rescale to Watts/m^2 as this is the final call to the imp BL solver
    for (int j = 1; j <= nj; ++j)
      for (int i = 1; i <= ni; ++i) ftl_1(i, j) = cp * ftl_1(i, j);
  }
}

}  // namespace lfric::physics
