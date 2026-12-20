// bones (socrates_bones.f90): the cheap corrections applied to move radiation-timestep
// fluxes to the (shorter) model timestep. Two paths are ported, matching what the
// lw_mts / sw_mts kernels call:
//  - bones_grey_emis_1d  : grey-emissivity surface-temperature correction (lw_mts)
//  - bones_solar_1d      : solar-zenith-angle (+ transmission / orographic) correction (sw_mts)
// Both are the profile-last ("l_last") 1d-tile path.
#include "physics/socrates/bones.hpp"

#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

#include "physics/fortran.hpp"
#include "physics/socrates/modules/rad_ccf.hpp"

namespace lfric::physics {

void bones_grey_emis_1d(int n_profile, int n_layer, int stride_layer, int n_tile, bool l_last,
                        const double* grey_albedo_tile_1d, const double* frac_tile_1d,
                        const double* t_tile_1d,
                        const double* heating_rate_1d_rts, double* heating_rate_1d_mts,
                        const double* flux_down_surf_rts, double* flux_down_surf_mts,
                        const double* flux_up_surf_rts, double* flux_up_surf_mts,
                        const double* flux_up_toa_rts, double* flux_up_toa_mts,
                        double* flux_up_tile_1d_mts) {
  using rad_ccf::stefan_boltzmann;
  const double sb = stefan_boltzmann;
  const double scaling = 1.0;  // grey-emissivity path: scaling = 1

  if (l_last) {
    for (int l = 1; l <= n_profile; ++l)
      for (int i = 1; i <= n_layer; ++i) {
        const int ll = stride_layer * (l - 1) + i;
        heating_rate_1d_mts[ll - 1] = heating_rate_1d_rts[ll - 1] * scaling;
      }
  } else {
    for (int i = 1; i <= n_layer; ++i)
      for (int l = 1; l <= n_profile; ++l) {
        const int ll = n_profile * (i - 1) + l;
        heating_rate_1d_mts[ll - 1] = heating_rate_1d_rts[ll - 1] * scaling;
      }
  }

  for (int l = 1; l <= n_profile; ++l) flux_down_surf_mts[l - 1] = flux_down_surf_rts[l - 1] * scaling;

  if (l_last) {
    for (int l = 1; l <= n_profile; ++l)
      for (int i = 1; i <= n_tile; ++i) {
        const int ll = n_tile * (l - 1) + i;
        flux_up_tile_1d_mts[ll - 1] =
            flux_down_surf_rts[l - 1] * grey_albedo_tile_1d[ll - 1] +
            (1.0 - grey_albedo_tile_1d[ll - 1]) * sb * fipow(t_tile_1d[ll - 1], 4);
      }
  } else {
    for (int i = 1; i <= n_tile; ++i)
      for (int l = 1; l <= n_profile; ++l) {
        const int ll = n_profile * (i - 1) + l;
        flux_up_tile_1d_mts[ll - 1] =
            flux_down_surf_rts[l - 1] * grey_albedo_tile_1d[ll - 1] +
            (1.0 - grey_albedo_tile_1d[ll - 1]) * sb * fipow(t_tile_1d[ll - 1], 4);
      }
  }

  if (l_last) {
    for (int l = 1; l <= n_profile; ++l) {
      const int ll = n_tile * (l - 1);
      double s = 0.0;
      for (int i = 1; i <= n_tile; ++i)
        s += flux_up_tile_1d_mts[(ll + i) - 1] * frac_tile_1d[(ll + i) - 1];
      flux_up_surf_mts[l - 1] = s;
    }
  } else {
    for (int l = 1; l <= n_profile; ++l) {
      double s = 0.0;
      for (int i = 1; i <= n_tile; ++i)
        s += flux_up_tile_1d_mts[l - 1 + (i - 1) * n_profile] * frac_tile_1d[l - 1 + (i - 1) * n_profile];
      flux_up_surf_mts[l - 1] = s;
    }
  }

  for (int l = 1; l <= n_profile; ++l)
    flux_up_toa_mts[l - 1] = flux_up_toa_rts[l - 1] + flux_up_surf_mts[l - 1] - flux_up_surf_rts[l - 1];
}

void bones_solar_1d(int n_profile, int n_layer, int stride_layer, int n_tile, bool l_last,
                    const double* cos_zen_rts, const double* lit_frac_rts, const double* cos_zen_mts,
                    const double* lit_frac_mts, bool l_trans_zen_correction, bool l_orog_corr,
                    const double* orog_corr_rts,
                    const double* heating_rate_1d_rts, double* heating_rate_1d_mts,
                    const double* flux_up_tile_1d_rts, double* flux_up_tile_1d_mts,
                    const double* flux_up_blue_tile_1d_rts, double* flux_up_blue_tile_1d_mts,
                    const double* flux_direct_toa_rts, double* flux_direct_toa_mts,
                    const double* flux_up_toa_rts, double* flux_up_toa_mts,
                    const double* flux_direct_surf_rts, double* flux_direct_surf_mts,
                    const double* flux_down_surf_rts, double* flux_down_surf_mts,
                    const double* flux_up_surf_rts, double* flux_up_surf_mts,
                    const double* flux_direct_blue_surf_rts, double* flux_direct_blue_surf_mts,
                    const double* flux_down_blue_surf_rts, double* flux_down_blue_surf_mts) {
  const double eps = std::numeric_limits<double>::epsilon();
  const double sqrt_eps = std::sqrt(eps);

  std::vector<double> orog(n_profile + 1, 1.0), trans(n_profile + 1, 1.0), czs(n_profile + 1, 0.0),
      sc1(n_profile + 1, 0.0), sc2(n_profile + 1, 0.0);

  for (int l = 1; l <= n_profile; ++l) orog[l] = l_orog_corr ? orog_corr_rts[l - 1] : 1.0;

  if (l_trans_zen_correction) {
    for (int l = 1; l <= n_profile; ++l) {
      if (cos_zen_rts[l - 1] > eps && cos_zen_mts[l - 1] > eps && flux_direct_surf_rts[l - 1] > eps &&
          flux_down_surf_rts[l - 1] > eps && orog[l] * flux_direct_toa_rts[l - 1] > flux_direct_surf_rts[l - 1] &&
          orog[l] > sqrt_eps) {
        const double ratio = flux_direct_surf_rts[l - 1] / (orog[l] * flux_direct_toa_rts[l - 1]);
        const double a = flux_direct_toa_rts[l - 1] * frpow(ratio, cos_zen_rts[l - 1] / cos_zen_mts[l - 1]);
        trans[l] = 1.0 + ((orog[l] - 0.5) * (a - flux_direct_surf_rts[l - 1] / orog[l])) / flux_down_surf_rts[l - 1];
      }
    }
  }

  for (int l = 1; l <= n_profile; ++l)
    czs[l] = (cos_zen_rts[l - 1] * lit_frac_rts[l - 1] > eps)
                 ? cos_zen_mts[l - 1] * lit_frac_mts[l - 1] / (cos_zen_rts[l - 1] * lit_frac_rts[l - 1])
                 : 0.0;

  for (int l = 1; l <= n_profile; ++l) sc1[l] = czs[l];
  // scale_field_1d_layer(heating_rate_1d_rts -> mts) with scaling = cos_zen_scaling
  if (l_last) {
    for (int l = 1; l <= n_profile; ++l)
      for (int i = 1; i <= n_layer; ++i) {
        const int ll = stride_layer * (l - 1) + i;
        heating_rate_1d_mts[ll - 1] = heating_rate_1d_rts[ll - 1] * sc1[l];
      }
  } else {
    for (int i = 1; i <= n_layer; ++i)
      for (int l = 1; l <= n_profile; ++l) {
        const int ll = n_profile * (i - 1) + l;
        heating_rate_1d_mts[ll - 1] = heating_rate_1d_rts[ll - 1] * sc1[l];
      }
  }
  for (int l = 1; l <= n_profile; ++l) {
    flux_direct_toa_mts[l - 1] = flux_direct_toa_rts[l - 1] * sc1[l];
    flux_up_toa_mts[l - 1] = flux_up_toa_rts[l - 1] * sc1[l];
  }

  for (int l = 1; l <= n_profile; ++l) sc2[l] = czs[l] * trans[l];
  // scale_field_1d_tile(flux_up_tile_1d / blue) with scaling = cos_zen_scaling * trans_zen_correction
  if (l_last) {
    for (int l = 1; l <= n_profile; ++l)
      for (int i = 1; i <= n_tile; ++i) {
        const int ll = n_tile * (l - 1) + i;
        flux_up_tile_1d_mts[ll - 1] = flux_up_tile_1d_rts[ll - 1] * sc2[l];
        flux_up_blue_tile_1d_mts[ll - 1] = flux_up_blue_tile_1d_rts[ll - 1] * sc2[l];
      }
  } else {
    for (int i = 1; i <= n_tile; ++i)
      for (int l = 1; l <= n_profile; ++l) {
        const int ll = n_profile * (i - 1) + l;
        flux_up_tile_1d_mts[ll - 1] = flux_up_tile_1d_rts[ll - 1] * sc2[l];
        flux_up_blue_tile_1d_mts[ll - 1] = flux_up_blue_tile_1d_rts[ll - 1] * sc2[l];
      }
  }
  for (int l = 1; l <= n_profile; ++l) {
    flux_direct_surf_mts[l - 1] = flux_direct_surf_rts[l - 1] * sc2[l];
    flux_down_surf_mts[l - 1] = flux_down_surf_rts[l - 1] * sc2[l];
    flux_up_surf_mts[l - 1] = flux_up_surf_rts[l - 1] * sc2[l];
    flux_direct_blue_surf_mts[l - 1] = flux_direct_blue_surf_rts[l - 1] * sc2[l];
    flux_down_blue_surf_mts[l - 1] = flux_down_blue_surf_rts[l - 1] * sc2[l];
  }

  // Adjust the top-of-atmosphere outgoing flux for the change in net surface flux
  for (int l = 1; l <= n_profile; ++l)
    flux_up_toa_mts[l - 1] =
        fmax2(0.0, flux_up_toa_mts[l - 1] - (trans[l] - 1.0) * czs[l] *
                                                   (flux_down_surf_rts[l - 1] - flux_up_surf_rts[l - 1]));
}

}  // namespace lfric::physics
