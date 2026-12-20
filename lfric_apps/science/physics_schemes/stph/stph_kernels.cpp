// Ports of lfric_atm's stochastic physics kernels (kernel/stph) and the science
// kernels its algorithms call. See stph_kernels.hpp. The expressions keep the
// Fortran's order of operations; integer factors are converted where the
// Fortran converts them.
#include "science/physics_schemes/stph/stph_kernels.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

#include "science/physics_schemes/um/qsat_mod.hpp"

namespace lfric::physics::stph {

namespace {
constexpr double pi = 3.141592653589793238462643383279502884197;  // constants_mod's PI (real(r_def))
inline double sq(double x) { return x * x; }
}  // namespace

void get_Pnm_star_code(double* Pnm_star, const double* latitude, int32_t stph_n_max, const int32_t* map_sp,
                       const int32_t* map_2d) {
  double* P = Pnm_star + (map_sp[0] - 1);  // P[i] is Pnm_star(map_sp(1) + i)
  const double sin_lat = std::sin(latitude[map_2d[0] - 1]);
  const double cos_lat = std::cos(latitude[map_2d[0] - 1]);
  P[0] = 1.0 / std::sqrt(4.0 * pi);
  int n_row = 0;
  for (int n = 0; n <= stph_n_max - 1; ++n) {
    n_row = n_row + n;
    const int np1_row = n_row + n + 1;
    const double coeff = (-1.0) * std::sqrt((2.0 * n + 3.0) / (2.0 * n + 2.0));
    P[np1_row + n + 1] = coeff * cos_lat * P[n_row + n];
  }
  n_row = 0;
  for (int n = 0; n <= stph_n_max - 1; ++n) {
    n_row = n_row + n;
    const int np1_row = n_row + n + 1;
    const double coeff = std::sqrt(2.0 * n + 3.0);
    P[np1_row + n] = coeff * sin_lat * P[n_row + n];
  }
  n_row = 1;
  for (int n = 2; n <= stph_n_max; ++n) {
    n_row = n_row + n;
    for (int m = 0; m <= n - 2; ++m) {
      const double fact_1st = std::sqrt((4.0 * n * n - 1) / double(n * n - m * m));
      const double fact_2nd =
          (-1.0) * std::sqrt((2.0 * n + 1) / (2.0 * n - 3.0) * (sq(n - 1.0) - double(m * m)) / double(n * n - m * m));
      P[n_row + m] = fact_1st * sin_lat * P[n_row - n + m] + fact_2nd * P[n_row - n - (n - 1) + m];
    }
  }
  n_row = 0;
  for (int n = 1; n <= stph_n_max; ++n) {
    n_row = n_row + n;
    for (int m = 1; m <= n; ++m) P[n_row + m] = P[n_row + m] * std::sqrt(2.0);
  }
}

void spectral_2_cs_code(double* fp, const double* longitude, const double* Pnm_star, int32_t dim1,
                        const double* coeffc_phase, const double* coeffs_phase, int32_t stph_level_bottom,
                        int32_t stph_level_top, int32_t stph_n_min, int32_t stph_n_max, const int32_t* map_hgt,
                        const int32_t* map_2d, const int32_t* map_sp) {
  const double* P = Pnm_star + (map_sp[0] - 1);
  const double lon = longitude[map_2d[0] - 1];
  double* f = fp + (map_hgt[0] - 1);
  auto at = [dim1](const double* c, int k, int j) { return c[(k - 1) + std::size_t(dim1) * (j - 1)]; };
  int n_row = 0;
  for (int n = 1; n <= stph_n_min - 1; ++n) n_row = n_row + n;
  for (int n = stph_n_min; n <= stph_n_max; ++n) {
    n_row = n_row + n;
    for (int m = 0; m <= n; ++m) {
      const double cos_fac = P[n_row + m] * std::cos(double(m) * lon);
      const double sin_fac = P[n_row + m] * std::sin(double(m) * lon);
      for (int k = stph_level_bottom; k <= stph_level_top; ++k)
        f[k] = f[k] + at(coeffc_phase, k, n_row + m) * cos_fac + at(coeffs_phase, k, n_row + m) * sin_fac;
    }
  }
}

void spt_convection_cfl_limit_cap_code(int32_t nlayers, double* dX_conv_cfl, const double* massflux_up,
                                       const double* fp_spt, const double* pressure, int32_t spt_level_bottom,
                                       int32_t spt_level_top, double dt, const int32_t* map_wth) {
  const int b = map_wth[0] - 1;
  bool mask_value = false;
  for (int k = spt_level_bottom + 1; k <= spt_level_top - 1; ++k) {
    const double cfl_value = massflux_up[b + k] * (1.0 + fp_spt[b + k]) * dt;
    if (cfl_value >= std::abs(pressure[b + k] - pressure[b + k - 1])) {
      mask_value = true;
      break;
    }
  }
  if (mask_value)
    for (int k = 1; k <= nlayers; ++k) dX_conv_cfl[b + k] = 0.0;
}

void spt_levels_cap_code(int32_t nlayers, double* dX, int32_t spt_level_bottom, int32_t spt_level_top,
                         int32_t spt_level_begin_tapering_bottom, int32_t spt_level_begin_tapering_top,
                         const int32_t* map_wth) {
  const int b = map_wth[0] - 1;
  for (int k = 0; k <= spt_level_bottom - 1; ++k) dX[b + k] = 0.0;
  for (int k = spt_level_bottom; k <= spt_level_begin_tapering_bottom; ++k) {
    const double f = double(k - spt_level_bottom) / double(spt_level_begin_tapering_bottom - spt_level_bottom);
    dX[b + k] = f * dX[b + k];
  }
  for (int k = spt_level_begin_tapering_top; k <= spt_level_top; ++k) {
    const double f = double(k - spt_level_begin_tapering_top) / double(spt_level_top - spt_level_begin_tapering_top);
    dX[b + k] = f * dX[b + k];
  }
  for (int k = spt_level_top + 1; k <= nlayers; ++k) dX[b + k] = 0.0;
}

void spt_orog_cap_code(double* dX, const double* fp_spt, const double* sd_orog, int32_t spt_level_bottom,
                       int32_t spt_level_top, double spt_orog_forcing_pattern_thresh, double spt_stddev_orog_thres,
                       const int32_t* map_wth, const int32_t* map_2d) {
  const int b = map_wth[0] - 1;
  bool orog_mask = false;
  for (int k = spt_level_bottom; k <= spt_level_top; ++k) {
    if (sd_orog[map_2d[0] - 1] > spt_stddev_orog_thres && std::abs(fp_spt[b + k]) > spt_orog_forcing_pattern_thresh) {
      orog_mask = true;
      break;
    }
  }
  if (orog_mask)
    for (int k = spt_level_bottom; k <= spt_level_top; ++k) dX[b + k] = 0.0;
}

void spt_saturation_cap_code(double* dtheta, double* dmv, const double* T_latest, const double* mv,
                             const double* pressure, bool spt_mse_conservation, int32_t spt_level_bottom,
                             int32_t spt_level_top, const int32_t* map_wth) {
  const int b = map_wth[0] - 1;
  for (int k = spt_level_bottom; k <= spt_level_top; ++k) {
    double qsat = 0.0;
    lfric::physics::qsat_wat_mix(&qsat, &T_latest[b + k], &pressure[b + k], 1);
    if (mv[b + k] + dmv[b + k] > qsat) {
      if (spt_mse_conservation) dtheta[b + k] = 0.0;
      dmv[b + k] = 0.0;
    }
  }
}

void spt_moisture_conservation_code(double* dmv, const double* mv, const double* rho_wth, const double* dz_wth,
                                    int32_t spt_level_bottom, int32_t spt_level_top, const int32_t* map_wth) {
  const int b = map_wth[0] - 1;
  double q_bef = 0.0, q_aft = 0.0;
  for (int k = spt_level_bottom; k <= spt_level_top; ++k) {
    q_bef = q_bef + rho_wth[b + k] * mv[b + k] * dz_wth[b + k];
    q_aft = q_aft + rho_wth[b + k] * (mv[b + k] + dmv[b + k]) * dz_wth[b + k];
  }
  const double alpha = q_bef / q_aft;
  for (int k = spt_level_bottom; k <= spt_level_top; ++k) dmv[b + k] = dmv[b + k] * alpha + mv[b + k] * (alpha - 1.0);
}

void skeb_conv_disp_code(double* cdisp, const double* rho, const double* diff_flux, const double* cape,
                         const double* height_wth, int32_t skeb_level_bottom, int32_t skeb_level_top, double gravity,
                         const int32_t* map_w3, const int32_t* map_wth, const int32_t* map_2d) {
  const int b3 = map_w3[0] - 1, bt = map_wth[0] - 1;
  double cape_kk = cape[map_2d[0] - 1];
  if (cape_kk < 0.01) cape_kk = 0.0;
  for (int k = skeb_level_bottom; k <= skeb_level_top; ++k)
    cdisp[b3 + k - 1] = std::abs(diff_flux[bt + k + 1] - diff_flux[bt + k - 1]) * cape_kk /
                        (gravity * rho[b3 + k - 1] * (height_wth[bt + k + 1] - height_wth[bt + k - 1]));
}

void skeb_vort_div_code(double* vorticity, double* divergence, const double* u_n, int32_t map_w2_sten_size,
                        const int32_t* map_w2_sten, const double* dx_at_w2, const double* wetrho_w3,
                        const double* wetrho_wth, const double* w_in_wth, const double* rdz_w3,
                        int32_t skeb_level_bottom, int32_t skeb_level_top, const double* panel_id,
                        const int32_t* map_pid_sten, const int32_t* map_w1, const int32_t* map_w3,
                        const int32_t* map_w2, const int32_t* map_wth, const int32_t* map_pid, int32_t ndf_w2) {
  // true_w2_map(df, s) and vec_dir(df, s), 1-based as the Fortran's
  const int ns = map_w2_sten_size;
  std::vector<int> true_w2_map(std::size_t(ndf_w2) * ns, 0), vec_dir(std::size_t(ndf_w2) * ns, 0);
  auto T = [&](int df, int s) -> int& { return true_w2_map[(df - 1) + std::size_t(ndf_w2) * (s - 1)]; };
  auto V = [&](int df, int s) -> int& { return vec_dir[(df - 1) + std::size_t(ndf_w2) * (s - 1)]; };
  auto S = [&](int df, int s) { return map_w2_sten[(df - 1) + std::size_t(ndf_w2) * (s - 1)]; };
  const int cell_panel = int(panel_id[map_pid[0] - 1]);
  for (int s = 1; s <= ns; ++s) {
    const int stencil_panel = int(panel_id[map_pid_sten[s - 1] - 1]);
    const int panel_edge = 10 * cell_panel + stencil_panel;
    switch (panel_edge) {
      case 41: case 32: case 16: case 25: case 64: case 53:
        T(1, s) = S(2, s); T(2, s) = S(3, s); T(3, s) = S(4, s); T(4, s) = S(1, s);
        V(1, s) = -1; V(2, s) = 1; V(3, s) = -1; V(4, s) = 1;
        break;
      case 14: case 23: case 61: case 52: case 46: case 35:
        T(1, s) = S(4, s); T(2, s) = S(1, s); T(3, s) = S(2, s); T(4, s) = S(3, s);
        V(1, s) = 1; V(2, s) = -1; V(3, s) = 1; V(4, s) = -1;
        break;
      default:
        for (int df = 1; df <= ndf_w2; ++df) {
          T(df, s) = S(df, s);
          V(df, s) = 1;
        }
    }
  }
  auto u = [&](int idx) { return u_n[idx - 1]; };
  auto dx = [&](int idx) { return dx_at_w2[idx - 1]; };
  for (int df = 1; df <= 3; df += 2) {
    if (vorticity[map_w1[df + 4 - 1] + skeb_level_bottom - 1] == 0.0) {
      const int sgn = ((df + 1) / 2) % 2 == 0 ? 1 : -1;  // (-1)**((df+1)/2)
      for (int k = skeb_level_bottom; k <= skeb_level_top; ++k) {
        vorticity[map_w1[df + 4 - 1] + k - 1 - 1] =
            double(sgn) * (double(V(df + 1, df + 1)) * u(T(df + 1, 1) + k - 1) - u(T(df + 1, df + 1) + k - 1)) /
                dx(map_w2[df - 1] + k - 1) -
            double(sgn) * (double(V(df, df + 2)) * u(T(df, df + 2) + k - 1) - u(T(df, 1) + k - 1)) /
                dx(map_w2[df + 1 - 1] + k - 1);
      }
    }
  }
  const int b3 = map_w3[0] - 1, bt = map_wth[0] - 1;
  for (int k = skeb_level_bottom + 1; k <= skeb_level_top - 1; ++k) {
    divergence[b3 + k - 1] = (wetrho_wth[bt + k] * w_in_wth[bt + k] - wetrho_wth[bt + k - 1] * w_in_wth[bt + k - 1]) *
                             rdz_w3[b3 + k - 1];
    divergence[b3 + k - 1] = (-1.0) * divergence[b3 + k - 1] / wetrho_w3[b3 + k - 1];
  }
}

void skeb_biharm_diss_code(double* ndisp, const double* vorticity, const double* divergence,
                           const int32_t* map_w3_sten, const double* dx_at_w2, int32_t skeb_level_bottom,
                           int32_t skeb_level_top, double dt, double* norm_xi, double* norm_div, bool norm_xi_flag,
                           bool norm_div_flag, const int32_t* map_w3, const int32_t* map_w1, const int32_t* map_w2) {
  auto vo = [&](int df, int k) { return vorticity[map_w1[df - 1] + k - 1 - 1]; };
  auto dv = [&](int s, int k) { return divergence[map_w3_sten[s - 1] + k - 1 - 1]; };
  auto dx = [&](int df, int k) { return dx_at_w2[map_w2[df - 1] + k - 1 - 1]; };
  const double amp_k = 3.0 / (128.0 * dt);
  for (int k = skeb_level_bottom; k <= skeb_level_top; ++k) {
    const double bx_xi = 0.5 * (sq((vo(7, k) - vo(8, k)) * dx(3, k)) + sq((vo(6, k) - vo(5, k)) * dx(3, k)));
    const double bx_div = 0.5 * (sq((dv(4, k) - dv(1, k)) * dx(3, k)) + sq((dv(1, k) - dv(2, k)) * dx(1, k)));
    const double by_xi = 0.5 * (sq((vo(7, k) - vo(6, k)) * dx(4, k)) + sq((vo(8, k) - vo(5, k)) * dx(4, k)));
    const double by_div = 0.5 * (sq((dv(5, k) - dv(1, k)) * dx(4, k)) + sq((dv(1, k) - dv(3, k)) * dx(2, k)));
    const int i3 = map_w3[0] + k - 1 - 1;
    ndisp[i3] = (bx_div + by_div + bx_xi + by_xi) * amp_k;
    if (norm_xi_flag) norm_xi[i3] = bx_xi + by_xi;
    if (norm_div_flag) norm_div[i3] = bx_div + by_div;
  }
}

void enforce_crit_code(int32_t nlayers, double* field_out, const double* field_in, int32_t stencil_size,
                       const int32_t* stencil_map, double crit, double enforce_val, int32_t level2km, int32_t ndf,
                       const int32_t* map) {
  const double logscale = 10.0 / double(level2km);
  for (int df = 1; df <= ndf; ++df) {
    for (int k = 0; k <= nlayers - 1; ++k) {
      const double levfac = std::max(0.1, std::log10(logscale * double(k + 1)));
      const double local_crit = crit / levfac;
      const int i = map[df - 1] + k - 1;
      if (field_in[i] > local_crit) {
        field_out[i] = enforce_val;
      } else {
        for (int dfs = 2; dfs <= stencil_size; ++dfs)
          if (field_in[stencil_map[(df - 1) + std::size_t(ndf) * (dfs - 1)] + k - 1] > local_crit)
            field_out[i] = 0.5 * field_in[i];
      }
    }
  }
}

void skeb_durot_code(double* du_rot_w2, const double* psif_hat, const double* dx_at_w2, int32_t skeb_level_bottom,
                     int32_t skeb_level_top, const int32_t* map_w2, const int32_t* map_w1) {
  for (int df = 1; df <= 4; ++df) {
    const int fac = (df == 1 || df == 4) ? -1 : 1;
    int dfp3, dfm1;
    if (df == 1) {
      dfp3 = df + 7;
      dfm1 = df + 3;
    } else {
      dfp3 = df + 3;
      dfm1 = df - 1;
    }
    for (int k = skeb_level_bottom; k <= skeb_level_top; ++k)
      du_rot_w2[map_w2[df - 1] + k - 1 - 1] =
          double(fac) * (psif_hat[map_w1[dfp3 - 1] + k - 1 - 1] - psif_hat[map_w1[df + 4 - 1] + k - 1 - 1]) /
          dx_at_w2[map_w2[dfm1 - 1] + k - 1 - 1];
  }
}

void skeb_dudiv_code(double* du_div_w2, const double* psif_hat, const int32_t* map_w3_sten, const double* dx_at_w2,
                     const double* latitude, int32_t skeb_level_bottom, int32_t skeb_level_top,
                     const int32_t* map_w2, const int32_t* map_2d) {
  for (int df = 1; df <= 4; ++df) {
    const int fac = (df == 1 || df == 4) ? -1 : 1;
    const double sgn = std::copysign(1.0, latitude[map_2d[df - 1] - 1]);
    for (int k = skeb_level_bottom; k <= skeb_level_top; ++k)
      du_div_w2[map_w2[df - 1] + k - 1 - 1] =
          double(fac) * sgn *
          (psif_hat[map_w3_sten[0] + k - 1 - 1] - psif_hat[map_w3_sten[df + 1 - 1] + k - 1 - 1]) /
          dx_at_w2[map_w2[df - 1] + k - 1 - 1];
  }
}

void skeb_levels_cap_code(int32_t nlayers, double* field_out, const double* field_in, int32_t skeb_level_bottom,
                          int32_t skeb_level_top, int32_t level2km, int32_t ndf_w2, const int32_t* map_w2) {
  const double logscale = 10.0 / double(level2km);
  for (int df = 1; df <= ndf_w2; ++df) {
    const int b = map_w2[df - 1] - 1;
    for (int k = 1; k <= skeb_level_bottom - 1; ++k) field_out[b + k - 1] = 0.0;
    if (skeb_level_bottom < level2km) {
      for (int k = skeb_level_bottom; k <= level2km; ++k) {
        const double lev_fraction = std::max(0.0, std::log10(logscale * double(k)));
        field_out[b + k - 1] = field_in[b + k - 1] * lev_fraction;
      }
    }
    for (int k = skeb_level_top - 2; k <= skeb_level_top; ++k) {
      const double lev_fraction = 0.25 * double(skeb_level_top - k + 1);
      field_out[b + k - 1] = field_in[b + k - 1] * lev_fraction;
    }
    for (int k = skeb_level_top + 1; k <= nlayers; ++k) field_out[b + k - 1] = 0.0;
  }
}

void wth_to_w0_average_code(int32_t nlayers, double* field_w0, const double* field_wth,
                            const double* rmultiplicity_w0, const int32_t* map_w0, const int32_t* map_wtheta) {
  for (int df = 1; df <= 4; ++df)
    for (int k = 0; k <= nlayers; ++k)
      field_w0[map_w0[df - 1] + k - 1] =
          field_w0[map_w0[df - 1] + k - 1] + field_wth[map_wtheta[0] + k - 1] * rmultiplicity_w0[map_w0[df - 1] - 1];
}

void w0_to_wth_average_code(int32_t nlayers, double* field_wth, const double* field_w0, const int32_t* map_wtheta,
                            const int32_t* map_w0) {
  for (int k = 0; k <= nlayers; ++k) {
    double& f = field_wth[map_wtheta[0] + k - 1];
    f = 0.0;
    for (int df = 1; df <= 4; ++df) f = f + field_w0[map_w0[df - 1] + k - 1] / 4.0;
  }
}

void w3_to_w1_average_code(int32_t nlayers, double* field_w1, const double* field_w3, const double* rmultiplicity_w1,
                           const int32_t* map_w1, const int32_t* map_w3) {
  for (int k = 0; k <= nlayers - 1; ++k)
    for (int df = 5; df <= 8; ++df) {
      const int i = map_w1[df - 1] + k - 1;
      field_w1[i] = field_w1[i] + field_w3[map_w3[0] + k - 1] * rmultiplicity_w1[i];
    }
}

void w1_to_w3_average_code(int32_t nlayers, double* field_w3, const double* field_w1, const int32_t* map_w3,
                           const int32_t* map_w1) {
  for (int k = 0; k <= nlayers - 1; ++k) {
    double& f = field_w3[map_w3[0] + k - 1];
    f = 0.0;
    for (int df = 5; df <= 8; ++df) f = f + field_w1[map_w1[df - 1] + k - 1] / 4.0;
  }
}

void enforce_upper_bound_code(int32_t nlayers, double* field, double upper_bound, double enforce_val, int32_t ndf,
                              const int32_t* map) {
  for (int k = 0; k <= nlayers - 1; ++k)
    for (int df = 1; df <= ndf; ++df)
      if (field[map[df - 1] + k - 1] > upper_bound) field[map[df - 1] + k - 1] = enforce_val;
}

}  // namespace lfric::physics::stph
