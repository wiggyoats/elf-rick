// jules_ssi_albedo_mod (JULES): sea and sea-ice surface albedos. Ported: the open-sea methods LFRic can
// select (i_sea_alb_method 2 = Barker, 3 = Jin, 4 = fixed); sea-ice points throw.
#include "physics/jules/jules_ssi_albedo_jls_mod.hpp"

#include <stdexcept>
#include <vector>

#include "physics/fortran.hpp"
#include "physics/jules/jin11_osa_mod.hpp"
#include "physics/jules/modules/jules_radiation_mod.hpp"
#include "physics/um/modules/water_constants_mod.hpp"

namespace lfric::physics {

namespace {
double alpham = 0.5, alphac = 0.8, dtice = 0.0;  // jules_sea_seaice_mod: set by jules_ssi_albedo_init
}

void jules_ssi_albedo_init(const lfric::NamelistFile& nml) {
  if (nml.get_logical("jules_sea_seaice", "l_ssice_albedo", false))
    throw std::runtime_error("jules_ssi_albedo: l_ssice_albedo not ported");
  if (nml.get_logical("jules_sea_seaice", "l_cice_alb", false))
    throw std::runtime_error("jules_ssi_albedo: l_cice_alb not ported");
  alpham = nml.raw("jules_sea_seaice", "alpham") ? nml.get_real("jules_sea_seaice", "alpham") : 0.5;
  alphac = nml.raw("jules_sea_seaice", "alphac") ? nml.get_real("jules_sea_seaice", "alphac") : 0.8;
  dtice = nml.get_real("jules_sea_seaice", "dtice");
}

void jules_ssi_albedo(const double* flandg, const double* aice, const double* /*tstar*/,
                      const double* tstar_sice_cat, const double* cosz, const double* ws_10m, const double* chloro,
                      int n_points, int n_band_dim, int n_bands, int /*nice*/, int nice_use,
                      const double* spec_band_bot, const double* spec_band_top, double* sa_sice, double* saos,
                      const int* sea_index, const int* ssi_index, const int* sice_index_ncat,
                      const double* sice_frac_ncat, const int* sice_pts_ncat, int sea_pts, double* alb_sicat,
                      double* penabs_rad_frac) {
  using namespace jules_radiation_mod;
  const double adifc = 0.06;
  const double chloro_constant = 5.0e-7;

  // saos(n_points, 2, n_band_dim)
  auto S = [&](int i, int j, int k) -> double& {
    return saos[(i - 1) + std::size_t(n_points) * ((j - 1) + 2 * std::size_t(k - 1))];
  };
  std::vector<double> saos_bb(std::size_t(n_points) * 2);
  auto B = [&](int i, int j) -> double& { return saos_bb[(i - 1) + std::size_t(n_points) * (j - 1)]; };

  if (i_sea_alb_method == 2) {
    for (int j = 1; j <= 2; ++j)
      for (int i = 1; i <= n_points; ++i) B(i, j) = 0.0;
    for (int j = 1; j <= n_points; ++j) {
      if (flandg[j - 1] < 1.0) {
        const double bx = 1.0 - cosz[j - 1];
        B(j, 1) = 0.0315 + 0.0421 * fipow(bx, 2) + 0.128 * fipow(bx, 3) - 0.04 * fipow(bx, 4) +
                  (3.12 / (5.68) + (0.074 * bx / (1.0))) * fipow(bx, 5);
        B(j, 2) = adifc;
      }
    }
    for (int k = 1; k <= n_band_dim; ++k)
      for (int j = 1; j <= 2; ++j)
        for (int i = 1; i <= n_points; ++i) S(i, j, k) = 0.0;
    if (l_spec_sea_alb && n_bands == 6) {
      const double spectralsea[6] = {0.000000, 1.444205, 1.799420, 0.5470291, 0.000000, 0.000000};
      for (int band = 1; band <= n_bands; ++band)
        for (int j = 1; j <= n_points; ++j) {
          S(j, 1, band) = B(j, 1) * spectralsea[band - 1];
          S(j, 2, band) = B(j, 2) * spectralsea[band - 1];
        }
    } else {
      for (int band = 1; band <= n_bands; ++band)
        for (int j = 1; j <= n_points; ++j) {
          S(j, 1, band) = B(j, 1);
          S(j, 2, band) = B(j, 2);
        }
    }
  } else if (i_sea_alb_method == 3) {
    std::vector<double> cosz_s(sea_pts), ws_10m_s(sea_pts), chloro_s(sea_pts);
    std::vector<double> saos_s(std::size_t(sea_pts) * 2 * n_bands);
    for (int j = 1; j <= sea_pts; ++j) {
      cosz_s[j - 1] = cosz[sea_index[j - 1] - 1];
      ws_10m_s[j - 1] = ws_10m[sea_index[j - 1] - 1];
      if (l_sea_alb_var_chl) chloro_s[j - 1] = chloro[sea_index[j - 1] - 1];
    }
    if (!l_sea_alb_var_chl)
      for (int j = 0; j < sea_pts; ++j) chloro_s[j] = chloro_constant;

    if (l_spec_sea_alb) {
      Jin11_osa(n_bands, spec_band_bot, spec_band_top, sea_pts, cosz_s.data(), ws_10m_s.data(), chloro_s.data(),
                saos_s.data());
      for (int k = 1; k <= n_band_dim; ++k)
        for (int j = 1; j <= 2; ++j)
          for (int i = 1; i <= n_points; ++i) S(i, j, k) = 0.0;
      for (int band = 1; band <= n_bands; ++band)
        for (int j = 1; j <= sea_pts; ++j) {
          S(sea_index[j - 1], 1, band) = saos_s[(j - 1) + std::size_t(sea_pts) * (0 + 2 * (band - 1))];
          S(sea_index[j - 1], 2, band) = saos_s[(j - 1) + std::size_t(sea_pts) * (1 + 2 * (band - 1))];
        }
    } else {
      throw std::runtime_error("jules_ssi_albedo: Jin11 broadband sea albedo (l_spec_sea_alb false) not ported");
    }
  } else if (i_sea_alb_method == 4) {
    for (int k = 1; k <= n_band_dim; ++k)
      for (int j = 1; j <= 2; ++j)
        for (int i = 1; i <= n_points; ++i) S(i, j, k) = fixed_sea_albedo;
  } else {
    throw std::runtime_error("jules_ssi_albedo: i_sea_alb_method does not have a valid setting (or not ported)");
  }

  for (int j = 1; j <= 4; ++j)
    for (int i = 1; i <= n_points; ++i) sa_sice[(i - 1) + std::size_t(n_points) * (j - 1)] = 0.0;

  for (int k = 1; k <= 4; ++k)
    for (int j = 1; j <= nice_use; ++j)
      for (int i = 1; i <= n_points; ++i) {
        const std::size_t ix = (i - 1) + std::size_t(n_points) * ((j - 1) + std::size_t(nice_use) * (k - 1));
        alb_sicat[ix] = 0.0;
        penabs_rad_frac[ix] = 0.0;
      }

  // Sea-ice albedo, the operational NWP scheme (l_ssice_albedo and l_cice_alb are false)
  const double tm = water_constants_mod::tm;
  const double tcice = tm - dtice;
  const double ice1 = (alpham - alphac) / dtice;
  const double ice2 = alpham - tm * ice1;
  auto SI = [&](int i, int n) { return (i - 1) + std::size_t(n_points) * (n - 1); };  // (n_points, nice_use)
  auto AS = [&](int i, int n, int band) -> double& {
    return alb_sicat[(i - 1) + std::size_t(n_points) * ((n - 1) + std::size_t(nice_use) * (band - 1))];
  };
  for (int n = 1; n <= nice_use; ++n) {
    for (int l = 1; l <= sice_pts_ncat[n - 1]; ++l) {
      const int ll = sice_index_ncat[SI(l, n)];
      const int j = ssi_index[ll - 1];
      if (tstar_sice_cat[SI(j, n)] < tcice)
        AS(ll, n, 1) = alphac;
      else
        AS(ll, n, 1) = ice1 * tstar_sice_cat[SI(j, n)] + ice2;
      if (AS(ll, n, 1) < 0.0) AS(ll, n, 1) = alpham;
      for (int band = 2; band <= 4; ++band) AS(ll, n, band) = AS(ll, n, 1);
    }
  }
  for (int band = 1; band <= 4; ++band)
    for (int n = 1; n <= nice_use; ++n)
      for (int l = 1; l <= sice_pts_ncat[n - 1]; ++l) {
        const int ll = sice_index_ncat[SI(l, n)];
        const int j = ssi_index[ll - 1];
        double& sa = sa_sice[(j - 1) + std::size_t(n_points) * (band - 1)];
        sa = sa + AS(ll, n, band) * sice_frac_ncat[SI(ll, n)] / aice[j - 1];
      }

}

}  // namespace lfric::physics
