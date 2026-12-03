// sfl_int (JULES jules/science/surface/sfl_int_mod.f90).
#include "physics/jules/sfl_int_mod.hpp"

#include <cmath>
#include <stdexcept>

#include "physics/fortran.hpp"
#include "physics/jules/modules/jules_surface_mod.hpp"
#include "physics/jules/modules/theta_field_sizes_mod.hpp"
#include "physics/jules/phi_m_h.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"

namespace lfric::physics {

void sfl_int(int points, int surft_pts, bool l_cdr10m_snow, V1<int> surft_index, V1<int> pts_index,
             V2<double> fld_sea, V2<double> vshr, V1<double> cd_std, V1<double> cd, V1<double> ch,
             V1<double> surft_frac, V1<double> z0m, V1<double> z0m_std, V1<double> z0h, V1<double> recip_l_mo,
             V1<double> v_s, V1<double> v_s_std, V2<double> z1_uv, V2<double> z1_tq, V1<double> db,
             strnewsfdiag& sf_diag, V2<double> cdr10m, V2<double> cdr10m_n, V2<double> cd10m_n, V1<double> chr1p5m,
             V1<double> chr10m) {
  using namespace jules_surface_mod;
  using planet_constants_mod::vkman;
  const int t_i_length = theta_field_sizes::t_i_length;
  const int t_j_length = theta_field_sizes::t_j_length;
  (void)cd;
  (void)v_s;
  (void)db;
  (void)z1_uv;
  (void)z1_tq;

  A2<double> z_wind(1, t_i_length, 1, t_j_length), z_temp(1, t_i_length, 1, t_j_length);
  A1<double> phi_m_obs(1, points), phi_h_obs(1, points);

  if (chr10m.p != nullptr && (sf_diag.l_t10m || sf_diag.l_q10m)) {
    for (int j = 1; j <= t_j_length; ++j)
      for (int i = 1; i <= t_i_length; ++i) {
        z_wind(i, j) = 0.0;
        z_temp(i, j) = 0.0;
      }
    for (int i = 1; i <= points; ++i) {
      phi_m_obs(i) = 0.0;
      phi_h_obs(i) = 0.0;
      chr10m(i) = 0.0;
    }
    for (int k = 1; k <= surft_pts; ++k) {
      const int l = surft_index(k);
      const int j = (pts_index(l) - 1) / t_i_length + 1;
      const int i = pts_index(l) - (j - 1) * t_i_length;
      z_wind(i, j) = z_obs_wind;
      z_temp(i, j) = z_obs_wind + z0h(l) - z0m(l);
    }
    phi_m_h(points, surft_pts, surft_index, pts_index, recip_l_mo, z_wind, z_temp, z0m, z0h, phi_m_obs, phi_h_obs);
    for (int k = 1; k <= surft_pts; ++k) {
      const int l = surft_index(k);
      const int j = (pts_index(l) - 1) / t_i_length + 1;
      const int i = pts_index(l) - (j - 1) * t_i_length;
      chr10m(l) = ch(l) * vshr(i, j) * phi_h_obs(l) / (vkman * v_s_std(l));
    }
  }

  for (int j = 1; j <= t_j_length; ++j)
    for (int i = 1; i <= t_i_length; ++i) {
      z_wind(i, j) = 0.0;
      z_temp(i, j) = 0.0;
    }
  for (int i = 1; i <= points; ++i) {
    phi_m_obs(i) = 0.0;
    phi_h_obs(i) = 0.0;
  }

  if (sf_diag.su10 || sf_diag.sv10 || sf_diag.st1p5 || sf_diag.sq1p5 || l_cdr10m_snow ||
      iscrntdiag == ip_scrndecpl2 || iscrntdiag == ip_scrndecpl3) {
    for (int k = 1; k <= surft_pts; ++k) {
      const int l = surft_index(k);
      const int j = (pts_index(l) - 1) / t_i_length + 1;
      const int i = pts_index(l) - (j - 1) * t_i_length;
      z_wind(i, j) = z_obs_wind;
      z_temp(i, j) = z_obs_tq + z0h(l) - z0m(l);
    }
    phi_m_h(points, surft_pts, surft_index, pts_index, recip_l_mo, z_wind, z_temp, z0m, z0h, phi_m_obs, phi_h_obs);
  }

  if (sf_diag.st1p5 || sf_diag.sq1p5 || iscrntdiag == ip_scrndecpl2 || iscrntdiag == ip_scrndecpl3) {
    if (iscrntdiag == ip_scrndecpl1) throw std::runtime_error("sfl_int: iscrntdiag = decpl1 not ported");
    for (int k = 1; k <= surft_pts; ++k) {
      const int l = surft_index(k);
      const int j = (pts_index(l) - 1) / t_i_length + 1;
      const int i = pts_index(l) - (j - 1) * t_i_length;
      chr1p5m(l) = ch(l) * vshr(i, j) * phi_h_obs(l) / (vkman * v_s_std(l));
    }
  }

  if (sf_diag.su10 || sf_diag.sv10 || l_cdr10m_snow) {
    if (eff_int) throw std::runtime_error("sfl_int: eff_int not ported");
    for (int k = 1; k <= surft_pts; ++k) {
      const int l = surft_index(k);
      const int j = (pts_index(l) - 1) / t_i_length + 1;
      const int i = pts_index(l) - (j - 1) * t_i_length;
      z_temp(i, j) = z_obs_tq + z0h(l) - z0m_std(l);
    }
    phi_m_h(points, surft_pts, surft_index, pts_index, recip_l_mo, z_wind, z_temp, z0m_std, z0h, phi_m_obs, phi_h_obs);
    for (int k = 1; k <= surft_pts; ++k) {
      const int l = surft_index(k);
      const int j = (pts_index(l) - 1) / t_i_length + 1;
      const int i = pts_index(l) - (j - 1) * t_i_length;
      cdr10m(i, j) = cdr10m(i, j) +
                     fld_sea(i, j) * surft_frac(l) * cd_std(l) * vshr(i, j) * phi_m_obs(l) / (vkman * v_s_std(l));
    }
  }

  if (sf_diag.suv10m_n) {
    for (int k = 1; k <= surft_pts; ++k) {
      const int l = surft_index(k);
      const int j = (pts_index(l) - 1) / t_i_length + 1;
      const int i = pts_index(l) - (j - 1) * t_i_length;
      cdr10m_n(i, j) = cdr10m_n(i, j) + fld_sea(i, j) * surft_frac(l) * cd_std(l) * vshr(i, j) *
                                            std::log(1.0 + z_wind(i, j) / z0m_std(l)) / (vkman * v_s_std(l));
      cd10m_n(i, j) =
          cd10m_n(i, j) + fld_sea(i, j) * surft_frac(l) * fipow(vkman / std::log(1.0 + z_wind(i, j) / z0m_std(l)), 2);
    }
  }
}

}  // namespace lfric::physics
