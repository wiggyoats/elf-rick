// jules_griddiag_sf_explicit (JULES jules/science/surface/jules_griddiag_sf_explicit_jls.f90).
#include "physics/jules/jules_griddiag_sf_explicit_jls.hpp"

#include <cmath>
#include <stdexcept>

#include "physics/fortran.hpp"
#include "physics/jules/modules/jules_science_fixes_mod.hpp"
#include "physics/jules/modules/jules_snow_mod.hpp"
#include "physics/jules/modules/jules_surface_mod.hpp"
#include "physics/jules/modules/theta_field_sizes_mod.hpp"
#include "physics/um/modules/bl_option_mod.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"

namespace lfric::physics {

void jules_griddiag_sf_explicit(int land_pts, int nice_use, V2<double> bq_1, V2<double> bt_1, V2<double> flandg,
                                V2<double> rhostar_land, V2<double> rhostar_ssi, V2<double> zh, V2<double> z0msea,
                                V2<double> fqw_1, V2<double> ftl_1, V2<double> rhokm_land, V2<double> rhokm_ssi,
                                V2<double> vshr_land, V2<double> vshr_ssi, V2<double> cd_ssi, V2<double> cd_land,
                                V2<double> rib_sea, V3<double> rib_ice, V3<double> z0m_ice, V3<double> z0h_ice,
                                V2<double> z0h_sea, V2<double> ice_fract, V2<double> rhokh_1_sice, V3<double> rhokh_sice_ncats,
                                V2<double> rhokh_sea, V1<int> ssi_index, V2<int> sice_index_ncat,
                                V2<double> sice_frac_ncat, V1<int> sice_pts_ncat,
                                strnewsfdiag& sf_diag, V2<double> rhostar, V2<double> rhokm_1, V2<double> rib,
                                V2<double> fb_surf, V2<double> u_s, V2<double> blendht, V2<double> rhokh,
                                V2<double> h_blend_orog, V2<double> z0hssi, V2<double> z0mssi, V2<double> z0m_eff, LandState* L,
                                V2<double> cdr10m) {
  using planet_constants_mod::g;
  constexpr double lb = 20.0;  // blend_h: blending height (m)
  const int t_i_length = theta_field_sizes::t_i_length;
  const int t_j_length = theta_field_sizes::t_j_length;
  (void)land_pts;
  if (jules_surface_mod::formdrag == jules_surface_mod::effective_z0)
    throw std::runtime_error("jules_griddiag_sf_explicit: formdrag = effective_z0 not ported");
  if (sf_diag.l_ra) throw std::runtime_error("jules_griddiag_sf_explicit: sf_diag%l_ra not ported");

  A2<double> fz0(1, t_i_length, 1, t_j_length), fz0h(1, t_i_length, 1, t_j_length),
      z0h_eff(1, t_i_length, 1, t_j_length);

  for (int j = 1; j <= t_j_length; ++j)
    for (int i = 1; i <= t_i_length; ++i) {
      h_blend_orog(i, j) = jules_surface_mod::h_blend_min;
      const double tmp1 = (1.0 - flandg(i, j)) * (1.0 - ice_fract(i, j));
      const double tmp2 = std::log(lb / z0msea(i, j));
      rib(i, j) = tmp1 * rib_sea(i, j);
      fz0(i, j) = tmp1 / fipow(tmp2, 2);
      fz0h(i, j) = tmp1 / (tmp2 * std::log(lb / z0h_sea(i, j)));
    }

  if (nice_use > 1) {
    for (int n = 1; n <= nice_use; ++n)
      for (int k = 1; k <= sice_pts_ncat(n); ++k) {
        const int l = sice_index_ncat(k, n);
        const int j = (ssi_index(l) - 1) / t_i_length + 1;
        const int i = ssi_index(l) - (j - 1) * t_i_length;
        const double tmp1 = (1.0 - flandg(i, j)) * sice_frac_ncat(l, n);
        const double tmp2 = std::log(lb / z0m_ice(i, j, n));
        rib(i, j) = rib(i, j) + tmp1 * rib_ice(i, j, n);
        fz0(i, j) = fz0(i, j) + tmp1 / fipow(tmp2, 2);
        fz0h(i, j) = fz0h(i, j) + tmp1 / (tmp2 * std::log(lb / z0h_ice(i, j, n)));
      }
  } else {
    for (int j = 1; j <= t_j_length; ++j)
      for (int i = 1; i <= t_i_length; ++i) {
        const double tmp1 = (1.0 - flandg(i, j)) * ice_fract(i, j);
        const double tmp2 = std::log(lb / z0m_ice(i, j, 1));
        rib(i, j) = rib(i, j) + tmp1 * rib_ice(i, j, 1);
        fz0(i, j) = fz0(i, j) + tmp1 / fipow(tmp2, 2);
        fz0h(i, j) = fz0h(i, j) + tmp1 / (tmp2 * std::log(lb / z0h_ice(i, j, 1)));
      }
  }

  if (L) {
    for (int n = 1; n <= L->nsurft; ++n)
      for (int k = 1; k <= L->surft_pts(n); ++k) {
        const int l = L->surft_index(k, n);
        const int j = (L->land_index(l) - 1) / t_i_length + 1;
        const int i = L->land_index(l) - (j - 1) * t_i_length;
        const double tmp1 = flandg(i, j) * L->frac_surft(l, n);
        const double tmp2 = std::log(lb / L->z0m_surft(l, n));
        rib(i, j) = rib(i, j) + tmp1 * L->rib_surft(l, n);
        fz0(i, j) = fz0(i, j) + tmp1 / fipow(tmp2, 2);
        fz0h(i, j) = fz0h(i, j) + tmp1 / (tmp2 * std::log(lb / L->z0h_surft(l, n)));
      }
  }

  for (int j = 1; j <= t_j_length; ++j)
    for (int i = 1; i <= t_i_length; ++i) {
      z0m_eff(i, j) = lb * std::exp(-std::sqrt(1.0 / fz0(i, j)));
      z0h_eff(i, j) = lb * std::exp(-std::sqrt(fz0(i, j)) / fz0h(i, j));
    }
  if (sf_diag.l_z0m_gb) {
    for (int j = 1; j <= t_j_length; ++j)
      for (int i = 1; i <= t_i_length; ++i) sf_diag.z0m_gb(i, j) = z0m_eff(i, j);
  }
  // formdrag /= effective_z0: no sf_orog_gb
  if (sf_diag.l_z0h_eff_gb) {
    for (int j = 1; j <= t_j_length; ++j)
      for (int i = 1; i <= t_i_length; ++i) sf_diag.z0h_eff_gb(i, j) = z0h_eff(i, j);
  }

  if (jules_science_fixes_mod::l_accurate_rho) {
    for (int j = 1; j <= t_j_length; ++j)
      for (int i = 1; i <= t_i_length; ++i)
        rhostar(i, j) = flandg(i, j) * rhostar_land(i, j) + (1.0 - flandg(i, j)) * rhostar_ssi(i, j);
  }

  for (int j = 1; j <= t_j_length; ++j)
    for (int i = 1; i <= t_i_length; ++i)
      rhokm_1(i, j) = flandg(i, j) * rhokm_land(i, j) + (1.0 - flandg(i, j)) * rhokm_ssi(i, j);

  if (nice_use > 1) {
    // leads and thickness categories
    for (int j = 1; j <= t_j_length; ++j)
      for (int i = 1; i <= t_i_length; ++i) {
        if (flandg(i, j) < 1.0) {
          rhokh(i, j) = (1.0 - flandg(i, j)) * (1.0 - ice_fract(i, j)) * rhokh_sea(i, j);
        } else {
          rhokh(i, j) = 0.0;
        }
      }
    for (int n = 1; n <= nice_use; ++n)
      for (int k = 1; k <= sice_pts_ncat(n); ++k) {
        const int l = sice_index_ncat(k, n);
        const int j = (ssi_index(l) - 1) / t_i_length + 1;
        const int i = ssi_index(l) - (j - 1) * t_i_length;
        rhokh(i, j) = rhokh(i, j) + (sice_frac_ncat(l, n) * rhokh_sice_ncats(i, j, n));
      }
  } else {
    for (int j = 1; j <= t_j_length; ++j)
      for (int i = 1; i <= t_i_length; ++i) {
        if (flandg(i, j) < 1.0) {
          rhokh(i, j) = (1.0 - flandg(i, j)) * rhokh_1_sice(i, j);
        } else {
          rhokh(i, j) = 0.0;
        }
      }
  }

  if (L) {
    for (int n = 1; n <= L->nsurft; ++n)
      for (int k = 1; k <= L->surft_pts(n); ++k) {
        const int l = L->surft_index(k, n);
        const int j = (L->land_index(l) - 1) / t_i_length + 1;
        const int i = L->land_index(l) - (j - 1) * t_i_length;
        rhokh(i, j) = rhokh(i, j) + flandg(i, j) * L->frac_surft(l, n) * L->rhokh_surft(l, n);
      }
  }
  for (int j = 1; j <= t_j_length; ++j)
    for (int i = 1; i <= t_i_length; ++i) {
      u_s(i, j) = std::sqrt(flandg(i, j) * cd_land(i, j) * vshr_land(i, j) * vshr_land(i, j) +
                            (1.0 - flandg(i, j)) * cd_ssi(i, j) * vshr_ssi(i, j) * vshr_ssi(i, j));
      const double bl_stress_grad = u_s(i, j) * u_s(i, j) / zh(i, j);
      if (bl_stress_grad > bl_option_mod::max_stress_grad) {
        u_s(i, j) = std::sqrt(zh(i, j) * bl_option_mod::max_stress_grad);
      }
      fb_surf(i, j) = g * (bt_1(i, j) * ftl_1(i, j) + bq_1(i, j) * fqw_1(i, j)) / rhostar(i, j);
    }

  for (int j = 1; j <= t_j_length; ++j)
    for (int i = 1; i <= t_i_length; ++i) {
      const double cd_gb = flandg(i, j) * cd_land(i, j) + (1.0 - flandg(i, j)) * cd_ssi(i, j);
      const double blendht_now = blendht(i, j);
      const double blendht_next = 2.0 * 220.0 * cd_gb;
      blendht(i, j) = 0.5 * (blendht_now + blendht_next);
    }

  // sf_aero: only fills the aerosol resistances of the land tiles and the sea/sea-ice grid
  // box (not used by the kernel).
  for (int j = 1; j <= t_j_length; ++j)
    for (int i = 1; i <= t_i_length; ++i) {
      z0mssi(i, j) = z0msea(i, j);
      z0hssi(i, j) = z0h_sea(i, j);
    }
  if (L) {
    for (int n = 1; n <= L->nsurft; ++n) {
      if (n <= int(jules_snow_mod::cansnowtile.size()) && jules_snow_mod::cansnowtile[n - 1]) {
        for (int l = 1; l <= L->land_pts; ++l) L->unload_backgrnd_pft(l, n) = 0.0;  // unload_rate_cnst(n)
        if (n <= int(jules_snow_mod::unload_rate_u.size()) && jules_snow_mod::unload_rate_u[n - 1] != 0.0) {
          for (int k = 1; k <= L->surft_pts(n); ++k) {
            const int l = L->surft_index(k, n);
            const int j = (L->land_index(l) - 1) / t_i_length + 1;
            const int i = L->land_index(l) - (j - 1) * t_i_length;
            const double ws10 = cdr10m(i, j) * vshr_land(i, j);
            L->unload_backgrnd_pft(l, n) = L->unload_backgrnd_pft(l, n) + jules_snow_mod::unload_rate_u[n - 1] * ws10;
          }
        }
      }
    }
  }
}

}  // namespace lfric::physics
