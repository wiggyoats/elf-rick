// Jin11_osa_mod (JULES): the Jin et al. (2011) open-sea albedo.
#include "physics/jules/jin11_osa_mod.hpp"

#include <cmath>
#include <stdexcept>
#include <vector>

#include "physics/fortran.hpp"
#include "physics/jules/modules/jules_science_fixes_mod.hpp"

namespace lfric::physics {

namespace {

#include "physics/jules/jin11_tables.inc"

// Jin11_check_inputs
void Jin11_check_inputs(int nd_points, const double* cosz_in, const double* ws_10m_in, const double* chloro_in,
                        double* cosz, double* ws_10m, double* chloro) {
  bool l_cosz_capped = false;
  for (int ipt = 0; ipt < nd_points; ++ipt) {
    if (cosz_in[ipt] < 0.0) {
      l_cosz_capped = true;
      cosz[ipt] = 0.0;
    } else if (cosz_in[ipt] > 1.0) {
      l_cosz_capped = true;
      cosz[ipt] = 1.0;
    } else {
      cosz[ipt] = cosz_in[ipt];
    }
  }
  if (l_cosz_capped) throw std::runtime_error("Jin11_check_inputs: Cos(sza) out of range 0-1");

  // (the Fortran only warns, errcode < 0, when the wind speed or chlorophyll is capped)
  for (int ipt = 0; ipt < nd_points; ++ipt) {
    if (ws_10m_in[ipt] < 0.0) {
      ws_10m[ipt] = 0.0;
    } else if (ws_10m_in[ipt] > 100.0) {
      ws_10m[ipt] = 100.0;
    } else {
      ws_10m[ipt] = ws_10m_in[ipt];
    }
  }
  for (int ipt = 0; ipt < nd_points; ++ipt) {
    if (chloro_in[ipt] < 0.0) {
      chloro[ipt] = 0.0;
    } else if (chloro_in[ipt] > 100.0e-3) {
      chloro[ipt] = 100.0e-3;
    } else {
      chloro[ipt] = chloro_in[ipt];
    }
  }
}

// Jin11_lin_interp_real
void Jin11_lin_interp_real(int nd_in, int nd_out, const double* x_in, const double* y_in, const double* x_out,
                           double* y_out) {
  std::vector<double> d_x_in(nd_in - 1), d_y_in(nd_in - 1);
  for (int jj = 1; jj <= nd_in - 1; ++jj) {
    d_x_in[jj - 1] = x_in[jj] - x_in[jj - 1];
    d_y_in[jj - 1] = y_in[jj] - y_in[jj - 1];
  }
  for (int ii = 1; ii <= nd_out; ++ii) {
    int st = -1;
    for (int jj = 1; jj <= nd_in - 1; ++jj) {
      if (x_in[jj] >= x_out[ii - 1]) {
        st = jj;
        break;
      }
    }
    if (st < 0) throw std::runtime_error("Jin11_lin_interp_real: Attempting to interpolate out of range");
    y_out[ii - 1] = y_in[st - 1] + ((x_out[ii - 1] - x_in[st - 1]) / d_x_in[st - 1]) * d_y_in[st - 1];
  }
}

// Jin11_regr_eq4
void Jin11_regr_eq4(int nd_cosz, int nd_points, const double* cosz, const double* sigma, double* zmod) {
  const double p[11] = {0.0152, -1.7873, 6.8972, -8.5778, 4.071, -7.6446, 0.1643, -7.8409, -3.5639, -2.3588, 10.0538};
  if (nd_cosz == 1) {
    for (int ipt = 0; ipt < nd_points; ++ipt) {
      zmod[ipt] = (p[0] + p[1] * cosz[0] + p[2] * fipow(cosz[0], 2) + p[3] * fipow(cosz[0], 3) + p[4] * sigma[ipt] +
                   p[5] * cosz[0] * sigma[ipt]) *
                  std::exp(p[6] + p[7] * cosz[0] + p[8] * fipow(cosz[0], 2) + p[9] * sigma[ipt] +
                           p[10] * cosz[0] * sigma[ipt]);
    }
  } else {
    if (nd_cosz != nd_points)
      throw std::runtime_error("Jin11_regr_eq4: Array length mismatch between wind and solar zenith angle");
    for (int ipt = 0; ipt < nd_points; ++ipt) {
      zmod[ipt] = (p[0] + p[1] * cosz[ipt] + p[2] * fipow(cosz[ipt], 2) + p[3] * fipow(cosz[ipt], 3) +
                   p[4] * sigma[ipt] + p[5] * cosz[ipt] * sigma[ipt]) *
                  std::exp(p[6] + p[7] * cosz[ipt] + p[8] * fipow(cosz[ipt], 2) + p[9] * sigma[ipt] +
                           p[10] * cosz[ipt] * sigma[ipt]);
    }
  }
}

// Jin11_get_refm (l_limit_refm = .false.)
void Jin11_get_refm(int nd_wl, const double* wl, double* refm) {
  Jin11_lin_interp_real(401, nd_wl, wl_lu, refm_lu, wl, refm);
}

// Jin11_get_r0
void Jin11_get_r0(int nd_cosz, int nd_points, double wl, const double* cosz, const double* chloro, double* r0) {
  const double aw440 = 0.00635;
  double chlabs[1], aw[1], bw[1];
  std::vector<double> ap(nd_points), bp550(nd_points), chl_v(nd_points), bbp(nd_points), hb(nd_points), f(nd_points),
      chloro_mgm3(nd_points);
  if (!(nd_cosz == 1 || nd_cosz == nd_points))
    throw std::runtime_error("Jin11_get_r0: nd_cosz is neither 1 nor nd_points");

  const double wl_nm[1] = {wl * 1.0e9};
  if (jules_science_fixes_mod::l_fix_osa_chloro) {
    for (int ipt = 0; ipt < nd_points; ++ipt) chloro_mgm3[ipt] = chloro[ipt] * 1.0e6;
  } else {
    for (int ipt = 0; ipt < nd_points; ++ipt) chloro_mgm3[ipt] = chloro[ipt] * 1.0e3;
  }

  Jin11_lin_interp_real(38, 1, wl_chlabs, chlabs_lu, wl_nm, chlabs);
  Jin11_lin_interp_real(128, 1, wl_aw, aw_lu, wl_nm, aw);
  Jin11_lin_interp_real(62, 1, wl_bw, bw_lu, wl_nm, bw);

  const double ylmd = std::exp(0.014 * (440.0 - wl_nm[0]));
  for (int ipt = 0; ipt < nd_points; ++ipt) {
    ap[ipt] = (0.06 * chlabs[0] * frpow(chloro_mgm3[ipt], 0.65)) +
              0.2 * (aw440 + 0.06 * frpow(chloro_mgm3[ipt], 0.65)) * ylmd;
    bp550[ipt] = 0.416 * frpow(chloro_mgm3[ipt], 0.766);
  }

  for (int ipt = 0; ipt < nd_points; ++ipt)
    if (chloro_mgm3[ipt] > 630.9)
      throw std::runtime_error("Jin11_get_r0: High chlorophyll concentration: function bbp is NEGATIVE.");

  for (int ipt = 0; ipt < nd_points; ++ipt) {
    if (chloro_mgm3[ipt] > 2.0) {
      chl_v[ipt] = 0.0;
      bbp[ipt] = (0.002 + 0.01 * (0.5 - 0.25 * std::log10(chloro_mgm3[ipt]))) * bp550[ipt];
    } else if (chloro_mgm3[ipt] > 0.02) {
      chl_v[ipt] = 0.5 * (std::log10(chloro_mgm3[ipt]) - 0.3);
      bbp[ipt] = (0.002 + 0.01 * (0.5 - 0.25 * std::log10(chloro_mgm3[ipt])) * frpow(wl_nm[0] / 550.0, chl_v[ipt])) *
                 bp550[ipt];
    } else {
      chl_v[ipt] = -1.0;
      bbp[ipt] = 0.01125 * (550.0 / wl_nm[0]) * bp550[ipt];
    }
  }

  for (int ipt = 0; ipt < nd_points; ++ipt) hb[ipt] = 0.5 * bw[0] / (0.5 * bw[0] + bbp[ipt]);

  if (nd_cosz == 1) {
    for (int ipt = 0; ipt < nd_points; ++ipt)
      f[ipt] = 0.6279 - 0.2227 * hb[ipt] - 0.0513 * fipow(hb[ipt], 2) + (-0.3119 + 0.2465 * hb[ipt]) * cosz[0];
  } else {
    for (int ipt = 0; ipt < nd_points; ++ipt)
      f[ipt] = 0.6279 - 0.2227 * hb[ipt] - 0.0513 * fipow(hb[ipt], 2) + (-0.3119 + 0.2465 * hb[ipt]) * cosz[ipt];
  }

  for (int ipt = 0; ipt < nd_points; ++ipt) r0[ipt] = f[ipt] * (0.5 * bw[0] + bbp[ipt]) / (aw[0] + ap[ipt]);
}

}  // namespace

void Jin11_osa(int nd_bands, const double* band_bot, const double* band_top, int nd_points, const double* cosz_in,
               const double* ws_10m_in, const double* chloro_in, double* osa) {
  const double bb_refm = 1.34;
  const double albedo_whitecap = 0.55;
  const double cosz_e[1] = {0.676};
  const double s_df_fit[4] = {-0.1482, -0.012, 0.1609, -0.0244};
  const double wl_min = 2.0e-8, wl_max = 5.0e-6;
  const int n_band_subsample = 50;

  const int np = nd_points;
  std::vector<double> cosz(np), ws_10m(np), chloro(np), alb_s_dr(np), alb_w_dr(np), alb_s_df(np), alb_w_df(np),
      alb_dr_tmp(np), alb_df_tmp(np), sigma(np), zmod_cosz(np), zmod_cosz_e(np), xx2(np), xx2_bb(np), rr0(np),
      rrr(np), r22(np), r00(np), r00_cosz_e(np), r11_cosz_e(np), foam_frac(np);
  double xx2_cosz_e[1], xx2_bb_cosz_e[1], rr0_cosz_e[1], rrr_cosz_e[1];
  bool l_broadband;
  int nd_wl;

  Jin11_check_inputs(np, cosz_in, ws_10m_in, chloro_in, cosz.data(), ws_10m.data(), chloro.data());

  for (int ipt = 0; ipt < np; ++ipt) sigma[ipt] = std::sqrt(0.003 + 0.00512 * ws_10m[ipt]);

  Jin11_regr_eq4(np, np, cosz.data(), sigma.data(), zmod_cosz.data());
  Jin11_regr_eq4(1, np, cosz_e, sigma.data(), zmod_cosz_e.data());

  if (nd_bands == 1 && band_bot[0] < 0.0 && band_top[0] < 0.0) {
    l_broadband = true;
    nd_wl = 1;
  } else {
    l_broadband = false;
    nd_wl = nd_bands * n_band_subsample;
  }

  std::vector<double> wl(nd_wl), refm(nd_wl);
  std::vector<int> ind_band_wls(std::size_t(nd_bands) * n_band_subsample);  // (ibd, iwl), column-major
  auto ind = [&](int ibd, int iwl) -> int& { return ind_band_wls[(ibd - 1) + std::size_t(nd_bands) * (iwl - 1)]; };
  std::vector<double> alb_dr_wl(std::size_t(np) * nd_wl), alb_df_wl(std::size_t(np) * nd_wl);
  auto dr = [&](int ipt, int iwl) -> double& { return alb_dr_wl[(ipt - 1) + std::size_t(np) * (iwl - 1)]; };
  auto df = [&](int ipt, int iwl) -> double& { return alb_df_wl[(ipt - 1) + std::size_t(np) * (iwl - 1)]; };

  if (l_broadband) {
    wl[0] = -1.0;
    ind(1, 1) = 1;
    for (int i = 0; i < np; ++i) alb_w_dr[i] = 0.006, alb_w_df[i] = 0.006;
  } else {
    for (int i = 0; i < np; ++i) alb_w_dr[i] = 0.0, alb_w_df[i] = 0.0;
    for (int ibd = 1; ibd <= nd_bands; ++ibd) {
      if (band_top[ibd - 1] < 0 || band_bot[ibd - 1] < 0)
        throw std::runtime_error("Jin11_osa: Attempting to mix broadband and spectral bands");
      const double bandwidth = band_top[ibd - 1] - band_bot[ibd - 1];
      const double wl_incr = bandwidth / (n_band_subsample - 1);
      for (int iwl = 1; iwl <= n_band_subsample; ++iwl) {
        ind(ibd, iwl) = iwl + ((ibd - 1) * n_band_subsample);
        double& w = wl[ind(ibd, iwl) - 1];
        w = band_bot[ibd - 1] + wl_incr * (iwl - 1);
        if (w < wl_min) {
          w = wl_min;
        } else if (w > wl_max) {
          w = wl_max;
        }
      }
    }
  }

  if (l_broadband) {
    refm[0] = bb_refm;
  } else {
    Jin11_get_refm(nd_wl, wl.data(), refm.data());
    for (int ipt = 0; ipt < np; ++ipt)
      r22[ipt] = 0.48168549 - (0.014894708 * sigma[ipt]) - (0.20703885 * fipow(sigma[ipt], 2));
    xx2_bb_cosz_e[0] = std::sqrt(1.0 - (1.0 - fipow(cosz_e[0], 2)) / fipow(bb_refm, 2));
    rrr_cosz_e[0] = 0.5 * (fipow((xx2_bb_cosz_e[0] - (bb_refm * cosz_e[0])) / (xx2_bb_cosz_e[0] + (bb_refm * cosz_e[0])), 2) +
                           fipow((cosz_e[0] - (bb_refm * xx2_bb_cosz_e[0])) / (cosz_e[0] + (bb_refm * xx2_bb_cosz_e[0])), 2));
  }

  for (int ipt = 0; ipt < np; ++ipt) {
    xx2_bb[ipt] = std::sqrt(1.0 - (1.0 - fipow(cosz[ipt], 2)) / fipow(bb_refm, 2));
    rrr[ipt] = 0.5 * (fipow((xx2_bb[ipt] - (bb_refm * cosz[ipt])) / (xx2_bb[ipt] + (bb_refm * cosz[ipt])), 2) +
                      fipow((cosz[ipt] - (bb_refm * xx2_bb[ipt])) / (cosz[ipt] + (bb_refm * xx2_bb[ipt])), 2));
    foam_frac[ipt] = fmin2(1.0, (2.95e-6) * frpow(ws_10m[ipt], 3.52));
  }

  for (int iwl = 1; iwl <= nd_wl; ++iwl) {
    const double rm = refm[iwl - 1];
    for (int ipt = 1; ipt <= np; ++ipt) {
      const int i = ipt - 1;
      xx2[i] = std::sqrt(1.0 - (1.0 - fipow(cosz[i], 2)) / fipow(rm, 2));
      rr0[i] = 0.5 * (fipow((xx2[i] - (rm * cosz[i])) / (xx2[i] + (rm * cosz[i])), 2) +
                      fipow((cosz[i] - (rm * xx2[i])) / (cosz[i] + (rm * xx2[i])), 2));
      alb_s_dr[i] = rr0[i] - ((rr0[i] / rrr[i]) * zmod_cosz[i]);
      alb_s_df[i] = s_df_fit[0] + s_df_fit[1] * sigma[i] + s_df_fit[2] * rm + s_df_fit[3] * sigma[i] * rm;
    }

    if (!l_broadband) {
      Jin11_get_r0(np, np, wl[iwl - 1], cosz.data(), chloro.data(), r00.data());
      for (int i = 0; i < np; ++i)
        alb_w_dr[i] = r00[i] * (1.0 - r22[i]) * (1.0 - alb_s_dr[i]) / (1.0 - r00[i] * r22[i]);

      xx2_cosz_e[0] = std::sqrt(1.0 - (1.0 - fipow(cosz_e[0], 2)) / fipow(rm, 2));
      rr0_cosz_e[0] = 0.5 * (fipow((xx2_cosz_e[0] - (rm * cosz_e[0])) / (xx2_cosz_e[0] + (rm * cosz_e[0])), 2) +
                             fipow((cosz_e[0] - (rm * xx2_cosz_e[0])) / (cosz_e[0] + (rm * xx2_cosz_e[0])), 2));

      Jin11_get_r0(1, np, wl[iwl - 1], cosz_e, chloro.data(), r00_cosz_e.data());
      for (int i = 0; i < np; ++i) {
        r11_cosz_e[i] = rr0_cosz_e[0] - zmod_cosz_e[i] * rr0_cosz_e[0] / rrr_cosz_e[0];
        alb_w_df[i] = r00_cosz_e[i] * (1.0 - r22[i]) * (1.0 - r11_cosz_e[i]) / (1.0 - r00_cosz_e[i] * r22[i]);
      }
    }

    for (int ipt = 1; ipt <= np; ++ipt) {
      const int i = ipt - 1;
      dr(ipt, iwl) = (1.0 - foam_frac[i]) * (alb_s_dr[i] + alb_w_dr[i]) + foam_frac[i] * albedo_whitecap;
      df(ipt, iwl) = (1.0 - foam_frac[i]) * (alb_s_df[i] + alb_w_df[i]) + foam_frac[i] * albedo_whitecap;
    }
  }

  // osa(ipt, j, ibd)
  auto O = [&](int ipt, int j, int ibd) -> double& {
    return osa[(ipt - 1) + std::size_t(np) * ((j - 1) + 2 * std::size_t(ibd - 1))];
  };
  for (int ibd = 1; ibd <= nd_bands; ++ibd)
    for (int ipt = 1; ipt <= np; ++ipt) {
      O(ipt, 1, ibd) = 0.0;
      O(ipt, 2, ibd) = 0.0;
    }

  // i_aggregate_method == 1
  if (l_broadband) {
    for (int ipt = 1; ipt <= np; ++ipt) {
      O(ipt, 1, 1) = dr(ipt, 1);
      O(ipt, 2, 1) = df(ipt, 1);
    }
  } else {
    for (int ibd = 1; ibd <= nd_bands; ++ibd) {
      for (int ipt = 0; ipt < np; ++ipt) alb_dr_tmp[ipt] = 0.0, alb_df_tmp[ipt] = 0.0;
      for (int iwl = 1; iwl <= n_band_subsample; ++iwl)
        for (int ipt = 1; ipt <= np; ++ipt) {
          alb_dr_tmp[ipt - 1] = alb_dr_tmp[ipt - 1] + dr(ipt, ind(ibd, iwl));
          alb_df_tmp[ipt - 1] = alb_df_tmp[ipt - 1] + df(ipt, ind(ibd, iwl));
        }
      for (int ipt = 1; ipt <= np; ++ipt) {
        O(ipt, 1, ibd) = alb_dr_tmp[ipt - 1] / n_band_subsample;
        O(ipt, 2, ibd) = alb_df_tmp[ipt - 1] / n_band_subsample;
      }
    }
  }
}

}  // namespace lfric::physics
