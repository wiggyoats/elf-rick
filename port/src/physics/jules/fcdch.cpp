// fcdch (JULES jules/science/surface/fcdch.f90).
#include "physics/jules/fcdch.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

#include "physics/fortran.hpp"
#include "physics/jules/modules/jules_sea_seaice_mod.hpp"
#include "physics/jules/modules/jules_surface_mod.hpp"
#include "physics/jules/modules/theta_field_sizes_mod.hpp"
#include "physics/jules/phi_m_h.hpp"
#include "physics/jules/phi_m_h_vol.hpp"
#include "physics/jules/sf_flux_mod.hpp"
#include "physics/jules/sf_resist_jls.hpp"
#include "physics/jules/sea_rough_int.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"
#include "physics/um/modules/water_constants_mod.hpp"

namespace lfric::physics {

void fcdch(int cor_mo_iter, int points, int surft_pts, V1<int> surft_index, V1<int> pts_index, V1<double> db,
           V2<double> vshr, V1<double> z0m, V1<double> z0h, V2<double> zh, V2<double> z1_uv, V2<double> z1_uv_top,
           V2<double> z1_tq, V2<double> z1_tq_top, V1<double> wind_profile_factor, V2<double> ddmfx, int i_surfalg,
           double charnock, V2<double> charnock_w, bool l_vegdrag, bool l_mo_buoyancy_calc, V1<double> cdv,
           V1<double> chv, V1<double> cdv_std, V1<double> v_s, V1<double> v_s_std, V1<double> recip_l_mo,
           V1<double> u_s_std, bool cansnowtile, V1<double> canopy, V1<double> catch_, V1<double> flake,
           V1<double> gc, V1<double> gcan_snow, V1<double> gc_irr_surft, V1<double> frac_irr_surft,
           V1<double> snowdep, V1<double> snow, V1<double> canhc, V1<double> dzsurf, V1<double> qstar,
           V1<double> q_elev, V1<double> radnet, V1<double> snowdepth, double timestep, V1<double> t_elev,
           V1<double> tsurf, V1<double> tstar, V1<double> vfrac, V1<double> emis, V1<double> emis_soil,
           V1<double> anthrop_heat, V1<double> alpha1, V1<double> hcons, V1<double> ashtf, V2<double> rhostar,
           V2<double> bq_1, V2<double> bt_1) {
  using namespace jules_surface_mod;
  using planet_constants_mod::cp;
  using water_constants_mod::lc;
  constexpr int can_model = 4;  // jules_vegetation_mod default (see sf_resist_jls.cpp)
  using planet_constants_mod::g;
  using planet_constants_mod::vkman;
  const int t_i_length = theta_field_sizes::t_i_length;
  constexpr double epsilon0 = std::numeric_limits<double>::epsilon();  // EPSILON(0.0)

  if (cor_mo_iter != Improve_Initial_Guess) throw std::runtime_error("fcdch: cor_mo_iter /= improved not ported");
  if (l_vegdrag) throw std::runtime_error("fcdch: l_vegdrag not ported");
  if (i_modiscopt != on) throw std::runtime_error("fcdch: i_modiscopt off not ported");
  if (srf_ex_cnv_gust != IP_SrfExWithCnv && srf_ex_cnv_gust != 0) throw std::runtime_error("fcdch: srf_ex_cnv_gust off not ported");

  A1<double> phi_m(1, points), phi_h(1, points);
  A2<double> wstrcnvgust(1, t_i_length, 1, theta_field_sizes::t_j_length);
  A1<int> indexi(1, surft_pts > 0 ? surft_pts : 1), indexj(1, surft_pts > 0 ? surft_pts : 1);

  // Locals of the l_mo_buoyancy_calc path (size 1 and unused otherwise)
  const int np = l_mo_buoyancy_calc ? points : 1;
  A1<double> chv_dim(1, np), chv_old(1, np), cdv_old(1, np), cdv_std_old(1, np), v_s_old(1, np),
      v_s_std_old(1, np), u_s_std_old(1, np), recip_l_mo_old(1, np), db_old(1, np), db_older(1, np),
      db_diff(1, np), db_diff_old(1, np), dq(1, np), epdt(1, np), fracaero_t(1, np), fracaero_s(1, np),
      resfs(1, np), resft(1, np), qstemp(1, np), rhokh(1, np), rhokh_can(1, np), ashtf_prime(1, np),
      fqw(1, np), epot(1, np), ftl(1, np), dtstar(1, np), gc_stom_surft(1, np), resfs_stom(1, np);
  constexpr double sea_point = 0.0;  // zero: the iterative buoyancy is only used for land points
  constexpr double tolerance = 0.25;  // tolerance value for convergence of db to 25%

  for (int l = 1; l <= points; ++l) {
    cdv(l) = 0.0;
    chv(l) = 0.0;
    cdv_std(l) = 0.0;
    v_s(l) = 0.0;
    v_s_std(l) = 0.0;
    u_s_std(l) = 0.0;
    recip_l_mo(l) = 0.0;
    phi_m(l) = 0.0;
    phi_h(l) = 0.0;
    if (l_mo_buoyancy_calc) {
      rhokh_can(l) = 0.0;
      dtstar(l) = 0.0;
      db_diff(l) = 0.0;
      db_diff_old(l) = 0.0;
      qstemp(l) = qstar(l);
      dq(l) = q_elev(l) - qstemp(l);
      gc_stom_surft(l) = gc(l);
    }
  }
  for (int k = 1; k <= surft_pts; ++k) {
    const int l = surft_index(k);
    indexj(k) = (pts_index(l) - 1) / t_i_length + 1;
    indexi(k) = pts_index(l) - (indexj(k) - 1) * t_i_length;
  }

  const int n_its = 8;  // Found typically 0.2% from converged value

  // cor_mo_iter == Improve_Initial_Guess
  {
    const double cnst_cndd_1a = cnst_cndd_1 / g;
    const double cnst_cndd_2a = cnst_cndd_2 / fipow(g, 2);
    if (srf_ex_cnv_gust == IP_SrfExWithCnv) for (int k = 1; k <= surft_pts; ++k) {
      const int j = indexj(k);
      const int i = indexi(k);
      const double wgst_tmp = fmin2(0.6, fmax2(0.0, ddmfx(i, j)));
      wstrcnvgust(i, j) = 0.067 * std::log(cnst_cndd_0 + cnst_cndd_1a * wgst_tmp + cnst_cndd_2a * fipow(wgst_tmp, 2));
    }
    for (int k = 1; k <= surft_pts; ++k) {
      const int l = surft_index(k);
      const int j = indexj(k);
      const int i = indexi(k);
      if (db(l) < 0.0 && vshr(i, j) < 2.0) {
        recip_l_mo(l) = -vkman / (beta_cnv_bl * beta_cnv_bl * beta_cnv_bl * zh(i, j));
      } else {
        recip_l_mo(l) = 0.0;
      }
    }
    // i_modiscopt == on
    phi_m_h_vol(points, surft_pts, surft_index, pts_index, recip_l_mo, z1_uv_top, z1_tq_top, z0m, z0h, phi_m, phi_h);
    for (int k = 1; k <= surft_pts; ++k) {
      const int l = surft_index(k);
      const int j = indexj(k);
      const int i = indexi(k);
      if (db(l) < 0.0 && vshr(i, j) < 2.0) {
        v_s_std(l) = beta_cnv_bl * std::sqrt(beta_cnv_bl * (vkman / phi_h(l)) * zh(i, j) * (-db(l)));
        v_s_std(l) = fmax2(v_s_std(l), (vkman / phi_m(l)) * vshr(i, j));
        v_s(l) = v_s_std(l);
      } else {
        v_s(l) = (vkman / phi_m(l)) * vshr(i, j);
        v_s_std(l) = v_s(l) * wind_profile_factor(l);
      }
      chv(l) = (vkman / phi_h(l)) * v_s_std(l);
      cdv(l) = (vkman / phi_m(l)) * v_s(l);
      cdv_std(l) = cdv(l) * (v_s_std(l) / v_s(l)) * wind_profile_factor(l);
    }

    if (l_mo_buoyancy_calc) {
      // Updated moisture resistance terms, calculated once and not in the iteration.
      for (int k = 1; k <= surft_pts; ++k) {
        const int l = surft_index(k);
        const int j = indexj(k);
        const int i = indexi(k);
        db_old(l) = db(l);
        db_older(l) = db(l);
        chv_dim(l) = chv(l) / vshr(i, j);
        epdt(l) = -rhostar(i, j) * chv(l) * dq(l) * timestep;
      }
      if (!l_aggregate && can_model == 4) {
        for (int k = 1; k <= surft_pts; ++k) {
          const int l = surft_index(k);
          const int j = indexj(k);
          const int i = indexi(k);
          rhokh_can(l) = rhostar(i, j) * cp / (43.0 / std::sqrt(cdv(l)));
        }
      }
      sf_resist(points, surft_pts, pts_index, surft_index, cansnowtile, canopy, catch_, chv_dim, dq, epdt, flake, gc,
                gcan_snow, gc_stom_surft, gc_irr_surft, frac_irr_surft, snowdep, snow, vshr, tstar, fracaero_t,
                fracaero_s, resfs, resft, resfs_stom, false, false);
    }

    for (int it = 1; it <= n_its; ++it) {
      if (l_mo_buoyancy_calc) {
        for (int k = 1; k <= surft_pts; ++k) {
          const int l = surft_index(k);
          const int j = indexj(k);
          const int i = indexi(k);
          rhokh(l) = rhostar(i, j) * chv(l);
        }
        // Latest sensible and latent heat fluxes from the latest exchange coefficients
        sf_flux(points, surft_pts, pts_index, surft_index, canhc, dzsurf, hcons, ashtf, qstemp, q_elev, radnet, resft,
                rhokh, snowdepth, timestep, t_elev, tsurf, tstar, vfrac, rhokh_can, z0h, z0m, z1_tq, lc, emis,
                emis_soil, 1.0, anthrop_heat, l_vegdrag, alpha1, ashtf_prime, fqw, epot, ftl, dtstar, sea_point,
                fracaero_s);
        for (int k = 1; k <= surft_pts; ++k) {
          const int l = surft_index(k);
          const int j = indexj(k);
          const int i = indexi(k);
          // l_vegdrag is .false. here (throws above)
          double dt = t_elev(l) - tstar(l) + (g / cp) * (z1_tq(i, j) + z0m(l) - z0h(l));
          dt = dt - dtstar(l);
          qstemp(l) = qstar(l) + alpha1(l) * dtstar(l);
          dq(l) = q_elev(l) - qstemp(l);
          db(l) = g * (bt_1(i, j) * dt + bq_1(i, j) * resft(l) * dq(l));
          db_diff_old(l) = db_diff(l);
          db_diff(l) = db(l) - db_old(l);
          // Oscillating (not monotonic) iteration: bisect
          if (db_diff(l) * db_diff_old(l) < 0.0) db(l) = 0.5 * (db_old(l) + db(l));
          // Store the current values in case of non-convergence within the maximum number of iterations
          db_older(l) = db_old(l);
          db_old(l) = db(l);
          chv_old(l) = chv(l);
          cdv_old(l) = cdv(l);
          cdv_std_old(l) = cdv_std(l);
          v_s_old(l) = v_s(l);
          v_s_std_old(l) = v_s_std(l);
          u_s_std_old(l) = u_s_std(l);
          recip_l_mo_old(l) = recip_l_mo(l);
        }
      }

      switch (i_surfalg) {
        case jules_sea_seaice_mod::ip_ss_surf_div_int:
        case jules_sea_seaice_mod::ip_ss_coare_mq:
        case jules_sea_seaice_mod::ip_ss_surf_div_int_coupled:
          sea_rough_int(points, surft_pts, surft_index, pts_index, charnock, charnock_w, v_s, recip_l_mo, z0m, z0h);
          break;
        default:
          break;
      }
      for (int k = 1; k <= surft_pts; ++k) {
        const int l = surft_index(k);
        const int j = indexj(k);
        const int i = indexi(k);
        const double b_flux = -chv(l) * db(l);
        double u_s2;
        if (vshr(i, j) > min_wind) {
          u_s2 = cdv(l) * vshr(i, j);
        } else {
          u_s2 = min_ustar;
        }
        const double u_s_std2 = cdv_std(l) * vshr(i, j);
        u_s_std(l) = std::sqrt(u_s_std2);
        if (db(l) < -epsilon0) {
          const double w_s = fmax2(frpow(zh(i, j) * b_flux, third), epsilon0);
          if (srf_ex_cnv_gust == 0) {
            v_s(l) = std::sqrt(0.5 * (beta_cnv_bl * beta_cnv_bl * w_s * w_s +
                                      std::sqrt(fipow(beta_cnv_bl * w_s, 4) + 4.0 * u_s2 * u_s2)));
            v_s_std(l) = std::sqrt(0.5 * (beta_cnv_bl * beta_cnv_bl * w_s * w_s +
                                          std::sqrt(fipow(beta_cnv_bl * w_s, 4) + 4.0 * u_s_std2 * u_s_std2)));
          } else {
          // srf_ex_cnv_gust == ip_srfexwithcnv
          v_s(l) = std::sqrt(0.5 * (beta_cnv_bl * beta_cnv_bl * w_s * w_s + fipow(wstrcnvgust(i, j), 2) +
                                    std::sqrt(fipow(fipow(beta_cnv_bl * w_s, 2) + fipow(wstrcnvgust(i, j), 2), 2) +
                                              4.0 * u_s2 * u_s2)));
          v_s_std(l) = std::sqrt(0.5 * (beta_cnv_bl * beta_cnv_bl * w_s * w_s + fipow(wstrcnvgust(i, j), 2) +
                                        std::sqrt(fipow(fipow(beta_cnv_bl * w_s, 2) + fipow(wstrcnvgust(i, j), 2), 2) +
                                                  4.0 * u_s_std2 * u_s_std2)));
          }
        } else {
          v_s(l) = std::sqrt(u_s2);
          v_s_std(l) = std::sqrt(u_s_std2);
        }
        if (v_s(l) > min_wind) {
          recip_l_mo(l) = -vkman * b_flux / (v_s(l) * v_s(l) * v_s(l));
        } else {
          recip_l_mo(l) = 1.0 / std::sqrt(epsilon0);
        }
        if (db(l) > Ri_m * z1_tq(i, j) * frpow(vshr(i, j) / z1_uv(i, j), 2.0)) {
          recip_l_mo(l) = 1.5 * frpow(Ri_m, 2.0) / z1_tq(i, j);
        }
      }
      phi_m_h_vol(points, surft_pts, surft_index, pts_index, recip_l_mo, z1_uv_top, z1_tq_top, z0m, z0h, phi_m, phi_h);
      for (int k = 1; k <= surft_pts; ++k) {
        const int l = surft_index(k);
        chv(l) = (vkman / phi_h(l)) * v_s_std(l);
        cdv(l) = (vkman / phi_m(l)) * v_s(l);
        cdv_std(l) = cdv(l) * (v_s_std(l) / v_s(l)) * wind_profile_factor(l);
      }
    }
  }

  if (l_mo_buoyancy_calc) {
    // Buoyancy not converged to within the tolerance: use the larger of the previous two transfer coefficients
    for (int k = 1; k <= surft_pts; ++k) {
      const int l = surft_index(k);
      if (std::fabs(db(l) - db_older(l)) > tolerance * db(l) && chv(l) < chv_old(l)) {
        chv(l) = chv_old(l);
        cdv(l) = cdv_old(l);
        cdv_std(l) = cdv_std_old(l);
        v_s(l) = v_s_old(l);
        v_s_std(l) = v_s_std_old(l);
        u_s_std(l) = u_s_std_old(l);
        recip_l_mo(l) = recip_l_mo_old(l);
      }
    }
  }

  for (int k = 1; k <= surft_pts; ++k) {
    const int l = surft_index(k);
    const int j = indexj(k);
    const int i = indexi(k);
    cdv(l) = cdv(l) / vshr(i, j);
    cdv_std(l) = cdv_std(l) / vshr(i, j);
    chv(l) = chv(l) / vshr(i, j);
  }
}

}  // namespace lfric::physics
