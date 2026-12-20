// conv_diag_comp_6a (UM convection/conv_diag-comp-6a.f90), ported for the lfric_atm
// BOMEX configuration: icvdiag = 1 (undilute parcel), cvdiag_inv = 0, iconv_congestus = 0,
// forced_cu = off or cbl_and_cu. Other options throw.
#include "science/physics_schemes/um/conv_diag_comp-6a.hpp"

#include <cmath>
#include <stdexcept>

#include "support/fortran.hpp"
#include "science/physics_schemes/um/cumulus_test_5a.hpp"
#include "science/physics_schemes/um/cv_parcel_neutral_dil.hpp"
#include "science/physics_schemes/um/lift_cond_lev_5a.hpp"
#include "science/physics_schemes/um/mean_w_layer.hpp"
#include "science/physics_schemes/um/modules/bl_option_mod.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/cv_run_mod.hpp"
#include "science/physics_schemes/um/modules/extrusion_config_mod.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"
#include "science/physics_schemes/um/parcel_ascent_5a.hpp"

namespace lfric::physics {

void conv_diag_comp_6a(int row_length, int rows, int bl_levels, int nunstable, V1<int> index_i, V1<int> index_j,
                       V3<double> p, V3<double> P_theta_lev, V3<double> exner_rho, V3<double> rho_theta,
                       V3<double> z_full, V3<double> z_half, V3<double> r_theta_levels, V3<double> qcf, V3<double> qcl,
                       V3<double> cloud_fraction, V2<double> pstar, V3<double> q, V3<double> theta,
                       V3<double> exner_theta_levels, V1<double> frac_land, V3<double> w_copy, V1<double> tv1_sd,
                       V1<double> bl_vscale2, V2<int> ntml, V2<int> ntpar, V2<int> nlcl, V2<int> cumulus,
                       V2<int> l_shallow, V2<int> l_congestus, V2<int> l_congestus2, V2<int> conv_type, V2<double> zh,
                       V2<double> zhpar, V2<double> dzh, V2<double> qcl_inv_top, V2<double> z_lcl,
                       V2<double> z_lcl_uv, V2<double> delthvu, V2<double> ql_ad, V2<double> cin, V2<double> cape,
                       V2<double> entrain_coef, V2<double> qsat_lcl) {
  using namespace bl_option_mod;
  using namespace cv_run_mod;
  using namespace planet_constants_mod;
  using water_constants_mod::tm;
  (void)l_congestus2; (void)z_lcl_uv; (void)rows; (void)row_length; (void)bl_levels; (void)p;
  const int model_levels = nlsizes_namelist_mod::model_levels;
  const double planet_radius = extrusion_config_mod::planet_radius;
  const double gamma_dry = grcp;
  constexpr double a_plume = 0.2, b_plume = 3.26, max_diag_thpert = 2.0;
  const int forced_cu = cloud_inputs_mod::forced_cu;  // cbl_and_cu with scheme pc2
  const int mbl = nlsizes_namelist_mod::bl_levels - 1;

  if (icvdiag != 1) throw std::runtime_error("conv_diag_comp_6a: icvdiag option not ported");
  if (cvdiag_inv != 0) throw std::runtime_error("conv_diag_comp_6a: cvdiag_inv option not ported");
  if (iconv_congestus != 0 && iconv_congestus != cv_run_mod::imdi) throw std::runtime_error("conv_diag_comp_6a: iconv_congestus not ported");
  if (limit_pert_opt != 2) throw std::runtime_error("conv_diag_comp_6a: limit_pert_opt not ported");
  if (iwtcs_diag2 != 0) throw std::runtime_error("conv_diag_comp_6a: iwtcs_diag2 not ported");
  if (cldbase_opt_sh == 1) throw std::runtime_error("conv_diag_comp_6a: cldbase_opt_sh grey closure not ported");
  if (forced_cu != cloud_inputs_mod::cbl_and_cu && forced_cu != cloud_inputs_mod::forced_cu_cca && forced_cu != cloud_inputs_mod::forced_cu_off)  // (the code only tests forced_cu >= on)
    throw std::runtime_error("conv_diag_comp_6a: forced_cu option not ported");

  const int n = nunstable;
  A1<int> cumulus_c(1, n), shallow_c(1, n), freeze_lev(1, n), ntml_c(1, n), nlcl_c(1, n), nlfc_c(1, n), k_plume(1, n),
      nlcl_min(1, n), ntinv_c(1, n), ntml_save(1, n), k_max(1, n), k_max_dil(1, n), k_neutral(1, n), k_neutral_dil(1, n);
  A1<double> zh_c(1, n), z_lcl_c(1, n), pstar_c(1, n), sl_plume(1, n), thv_pert(1, n), qw_plume(1, n), t_lcl(1, n),
      p_lcl(1, n), zlcl_c(1, n), qsat_lcl_c(1, n), zh2(1, n), max_buoy(1, n), max_buoy_dil(1, n), ql_ad_c(1, n),
      delthvu_c(1, n), cape_c(1, n), cin_c(1, n), w_avg(1, n), zh_itop_c(1, n), delthvu_add(1, n), pot_en(1, n),
      zh_save(1, n);
  A2<double> dmass_theta(1, n, 1, model_levels - 1), t(1, n, 1, model_levels), t_parc(1, n, 1, model_levels),
      q_c(1, n, 1, model_levels), qcl_c(1, n, 1, model_levels), qcf_c(1, n, 1, model_levels),
      z_full_c(1, n, 1, model_levels), z_half_c(1, n, 1, model_levels), exner_theta_levels_c(1, n, 1, model_levels),
      exner_rho_c(1, n, 1, model_levels), P_c(1, n, 1, model_levels), P_theta_lev_c(1, n, 1, model_levels),
      cloud_fraction_c(1, n, 1, model_levels), qw(1, n, 1, model_levels), tl(1, n, 1, model_levels),
      svl(1, n, 1, model_levels), t_dens_env(1, n, 1, model_levels), ql_parc_c(1, n, 1, model_levels),
      buoyancy(1, n, 1, model_levels), buoyancy_dil(1, n, 1, model_levels), env_svl(1, n, 1, model_levels),
      par_svl(1, n, 1, model_levels), par_svl_dil(1, n, 1, model_levels), denv_bydz(1, n, 1, model_levels),
      dpar_bydz(1, n, 1, model_levels), dqsatdz(1, n, 1, model_levels), t_parc_dil(1, n, 1, model_levels),
      entrain_fraction(1, n, 1, model_levels), buoy_use(1, n, 1, model_levels);
  const bool l_dilute = false;

  const int mbl_levels = model_levels;  // mbl is bl_levels-1 (set above)
  (void)mbl_levels;

  for (int ii = 1; ii <= n; ++ii) {
    cumulus_c(ii) = 0;
    shallow_c(ii) = 0;
    freeze_lev(ii) = 1;
    ntml_c(ii) = 1;
    nlcl_c(ii) = 1;
    nlfc_c(ii) = 0;
  }

  for (int k = 1; k <= model_levels - 1; ++k)
    for (int ii = 1; ii <= n; ++ii) {
      const int i = index_i(ii), j = index_j(ii);
      const double r_over_a = r_theta_levels(i, j, k) / planet_radius;
      dmass_theta(ii, k) = rho_theta(i, j, k) * r_over_a * r_over_a * (z_half(i, j, k + 1) - z_half(i, j, k));
    }

  for (int ii = 1; ii <= n; ++ii) {
    const int i = index_i(ii), j = index_j(ii);
    zh_c(ii) = zh(i, j);
    z_lcl_c(ii) = z_half(i, j, nlcl_c(ii) + 1);
    pstar_c(ii) = pstar(i, j);
  }

  for (int k = 1; k <= model_levels; ++k)
    for (int ii = 1; ii <= n; ++ii) {
      const int i = index_i(ii), j = index_j(ii);
      t(ii, k) = theta(i, j, k) * exner_theta_levels(i, j, k);
      t_parc(ii, k) = t(ii, k);
      q_c(ii, k) = q(i, j, k);
      qcl_c(ii, k) = qcl(i, j, k);
      qcf_c(ii, k) = qcf(i, j, k);
      z_full_c(ii, k) = z_full(i, j, k);
      z_half_c(ii, k) = z_half(i, j, k);
      exner_theta_levels_c(ii, k) = exner_theta_levels(i, j, k);
      exner_rho_c(ii, k) = exner_rho(i, j, k);
      P_c(ii, k) = p(i, j, k);
      P_theta_lev_c(ii, k) = P_theta_lev(i, j, k);
      cloud_fraction_c(ii, k) = cloud_fraction(i, j, k);
    }

  for (int k = 1; k <= model_levels; ++k)
    for (int ii = 1; ii <= n; ++ii) {
      qw(ii, k) = q_c(ii, k) + qcl_c(ii, k) + qcf_c(ii, k);
      tl(ii, k) = t(ii, k) - lcrcp * qcl_c(ii, k) - lsrcp * qcf_c(ii, k);
      svl(ii, k) = (tl(ii, k) + gamma_dry * z_full_c(ii, k)) * (one + c_virtual * qw(ii, k));
      t_dens_env(ii, k) = t(ii, k) * (one + c_virtual * q_c(ii, k) - qcl_c(ii, k) - qcf_c(ii, k));
    }

  for (int ii = 1; ii <= n; ++ii) {
    k_plume(ii) = 1;
    const double z_surf = 0.1 * zh_c(ii);
    while (z_full_c(ii, k_plume(ii)) < z_surf && svl(ii, k_plume(ii) + 1) < svl(ii, k_plume(ii))) k_plume(ii) = k_plume(ii) + 1;
  }

  double a_plume_use = a_plume;
  if (forced_cu >= on) a_plume_use = zero;
  // limit_pert_opt == 2
  for (int ii = 1; ii <= n; ++ii) {
    sl_plume(ii) = tl(ii, k_plume(ii)) + gamma_dry * z_full_c(ii, k_plume(ii));
    thv_pert(ii) = fmin2(fmax2(a_plume_use, fmin2(max_t_grad * zh_c(ii), b_plume * tv1_sd(ii))), max_diag_thpert);
    qw_plume(ii) = qw(ii, k_plume(ii));
  }

  for (int j = 1; j <= rows; ++j)
    for (int i = 1; i <= row_length; ++i) zh(i, j) = z_half(i, j, ntml(i, j) + 1);

  lift_cond_lev(n, model_levels, k_plume, pstar_c, q_c, t, P_theta_lev_c, exner_rho_c, z_half_c, t_lcl, p_lcl, zlcl_c,
                qsat_lcl_c);

  for (int ii = 1; ii <= n; ++ii) {
    int k = 3;
    while (z_half_c(ii, k) < 150.0 && k < mbl) k = k + 1;
    nlcl_min(ii) = k - 1;
  }

  for (int ii = 1; ii <= n; ++ii) {
    const int i = index_i(ii), j = index_j(ii);
    zh_c(ii) = zh(i, j);
    zh2(ii) = zh_c(ii);
    z_lcl(i, j) = zlcl_c(ii);
    qsat_lcl(i, j) = qsat_lcl_c(ii);
  }

  for (int k = 2; k <= model_levels; ++k)
    for (int ii = 1; ii <= n; ++ii) {
      if (p_lcl(ii) < P_c(ii, k)) {
        nlcl_c(ii) = k - 1;
        z_lcl_c(ii) = z_half_c(ii, nlcl_c(ii) + 1);
      }
      if (t(ii, k) < tm && t(ii, k - 1) >= tm) {
        if (freeze_lev(ii) == 1) freeze_lev(ii) = k;
      }
    }

  for (int ii = 1; ii <= n; ++ii) {
    const int i = index_i(ii), j = index_j(ii);
    nlcl(i, j) = nlcl_c(ii);
    z_lcl_uv(i, j) = z_full_c(ii, nlcl_c(ii));
  }

  // icvdiag == 1
  parcel_ascent(n, model_levels, nlcl_c, k_plume, l_dilute, sl_plume, qw_plume, t, tl, qcl_c, qcf_c, qw, t_dens_env,
                P_theta_lev_c, exner_theta_levels_c, z_full_c, entrain_fraction, t_parc, t_parc_dil, ql_parc_c,
                buoyancy, buoyancy_dil, env_svl, par_svl, par_svl_dil, denv_bydz, dpar_bydz, dqsatdz);

  // cvdiag_inv == 0
  cv_parcel_neutral_dil(n, nlcl_c, k_plume, l_dilute, z_lcl_c, thv_pert, z_full_c, z_half_c, exner_theta_levels_c,
                        buoyancy, buoyancy_dil, t_dens_env, dqsatdz, zh_c, k_max, k_max_dil, k_neutral, k_neutral_dil,
                        max_buoy, max_buoy_dil, ql_ad_c, delthvu_c, cape_c, cin_c);

  for (int ii = 1; ii <= n; ++ii) {
    ntml_c(ii) = k_neutral(ii);
    ntinv_c(ii) = ntml_c(ii);
    zh_itop_c(ii) = -one;
  }
  for (int k = 1; k <= model_levels; ++k)
    for (int ii = 1; ii <= n; ++ii) buoy_use(ii, k) = buoyancy(ii, k) + thv_pert(ii);

  if (forced_cu >= on || bl_res_inv != off) {
    for (int k = 2; k <= model_levels - 1; ++k)
      for (int ii = 1; ii <= n; ++ii)
        if (nlfc_c(ii) == 0 && k > nlcl_c(ii) && buoy_use(ii, k) > zero) nlfc_c(ii) = k;

    for (int ii = 1; ii <= n; ++ii) {
      delthvu_add(ii) = zero;
      int k = ntml_c(ii);
      double z_neut;
      if (std::fabs(buoy_use(ii, k) - buoy_use(ii, k + 1)) > zero) {
        z_neut = z_full_c(ii, k) - buoy_use(ii, k) * (z_full_c(ii, k + 1) - z_full_c(ii, k)) / (buoy_use(ii, k + 1) - buoy_use(ii, k));
      } else {
        z_neut = z_full_c(ii, k);
      }
      double dz = z_full_c(ii, k + 1) - z_neut;
      pot_en(ii) = -one_half * buoy_use(ii, k + 1) * dz * g / t_dens_env(ii, k + 1);
      if (pot_en(ii) > bl_vscale2(ii)) {
        zh_itop_c(ii) = fmax2(zh_c(ii), z_neut - 2.0 * bl_vscale2(ii) * t_dens_env(ii, k + 1) / (buoy_use(ii, k + 1) * g));
      }
    }

    for (int k = 2; k <= model_levels - 1; ++k) {
      for (int ii = 1; ii <= n; ++ii) {
        if (zh_itop_c(ii) < zero && k >= ntml_c(ii) + 1) {
          const double dz = z_full_c(ii, k + 1) - z_full_c(ii, k);
          const double buoy_ave = one_half * (buoy_use(ii, k) + buoy_use(ii, k + 1));
          const double dpe = -buoy_ave * dz * g / t_dens_env(ii, k);
          if (pot_en(ii) + dpe > bl_vscale2(ii)) {
            zh_itop_c(ii) = fmax2(zh_c(ii), z_full_c(ii, k) + (pot_en(ii) - bl_vscale2(ii)) * t_dens_env(ii, k) / (buoy_ave * g));
            if (zh_itop_c(ii) >= z_half_c(ii, k + 1)) ntinv_c(ii) = k;
            else ntinv_c(ii) = k - 1;
            if (delthvu_add(ii) > zero) delthvu_c(ii) = delthvu_c(ii) + delthvu_add(ii);
          } else {
            pot_en(ii) = pot_en(ii) + dpe;
            const double dz2 = z_half_c(ii, k + 1) - z_half_c(ii, k);
            delthvu_add(ii) = delthvu_add(ii) + buoy_use(ii, k) * dz2 / exner_theta_levels_c(ii, k);
          }
        }
      }
    }

    for (int ii = 1; ii <= n; ++ii) {
      ntml_save(ii) = ntml_c(ii);
      zh_save(ii) = zh_c(ii);
      if (ntinv_c(ii) > nlfc_c(ii)) {
        ntml_c(ii) = ntinv_c(ii);
        zh_c(ii) = zh_itop_c(ii);
        const int k = ntinv_c(ii);
        if (ntinv_c(ii) > nlcl_c(ii) && denv_bydz(ii, k + 1) < 1.25 * dpar_bydz(ii, k + 1)) cumulus_c(ii) = 1;
      }
    }
  }

  mean_w_layer(n, model_levels, ntml_c, index_i, index_j, 1500.0, z_full_c, z_half_c, w_copy, dmass_theta, w_avg);

  for (int j = 1; j <= rows; ++j)
    for (int i = 1; i <= row_length; ++i) conv_type(i, j) = 0;

  cumulus_test(n, mbl, ntml_c, k_plume, zh_c, frac_land, qw, cloud_fraction_c, z_full_c, z_lcl_c, nlcl_c, cumulus_c);

  // iconv_congestus == 0, cvdiag_inv == 0
  for (int ii = 1; ii <= n; ++ii) {
    const int i = index_i(ii), j = index_j(ii);
    if (cumulus_c(ii)) {
      conv_type(i, j) = 8;
      const int ntpar_l = ntml_c(ii);
      if (z_full_c(ii, ntpar_l) <= 2500.0 || t(ii, ntpar_l) >= tm) {
        if (l_dilute || iconv_deep == 2) {
          throw std::runtime_error("conv_diag_comp_6a: iconv_deep == 2 not ported");
        } else {
          if (w_avg(ii) < cvdiag_sh_wtest) {
            shallow_c(ii) = 1;
            conv_type(i, j) = 1;
          }
        }
      }
    }
  }

  // iwtcs_diag2 = 0
  for (int ii = 1; ii <= n; ++ii) {
    const int i = index_i(ii), j = index_j(ii);
    if (conv_type(i, j) >= 1 && conv_type(i, j) <= 4) shallow_c(ii) = 1;
    else shallow_c(ii) = 0;
  }

  for (int ii = 1; ii <= n; ++ii) {
    const int i = index_i(ii), j = index_j(ii);
    if (cumulus_c(ii)) {
      if (p_lcl(ii) < P_theta_lev_c(ii, nlcl_c(ii) + 1)) nlcl_c(ii) = nlcl_c(ii) + 1;
    } else {
      if (ntml_c(ii) > mbl) {
        ntml_c(ii) = mbl;
        zh_c(ii) = z_half_c(ii, mbl + 1);
      }
    }
    nlcl_c(ii) = nlcl_min(ii) > nlcl_c(ii) ? nlcl_min(ii) : nlcl_c(ii);
    if (ntml_c(ii) - nlcl_c(ii) <= 2) {
      cumulus_c(ii) = 0;
      shallow_c(ii) = 0;
      l_congestus(i, j) = 0;
    }
  }

  for (int ii = 1; ii <= n; ++ii) {
    const int i = index_i(ii), j = index_j(ii);
    delthvu(i, j) = delthvu_c(ii);
    cape(i, j) = cape_c(ii);
    cin(i, j) = cin_c(ii);
    ql_ad(i, j) = ql_ad_c(ii);
    ntpar(i, j) = ntml_c(ii);
    zh(i, j) = zh_c(ii);
    zhpar(i, j) = zh_c(ii);
    if (cumulus_c(ii)) {
      ntml(i, j) = nlcl_c(ii);
      zh(i, j) = z_half_c(ii, nlcl_c(ii) + 1);
    } else {
      ntml(i, j) = ntml_c(ii);
    }
    nlcl(i, j) = nlcl_c(ii);
    z_lcl_uv(i, j) = z_full_c(ii, nlcl_c(ii));
    if (nlcl_c(ii) > mbl) {
      nlcl(i, j) = mbl;
      z_lcl_uv(i, j) = z_full_c(ii, mbl - 1);
    }
  }

  if (l_reset_neg_delthvu) {
    for (int ii = 1; ii <= n; ++ii) {
      if (cumulus_c(ii) && delthvu_c(ii) <= zero) {
        const int i = index_i(ii), j = index_j(ii);
        conv_type(i, j) = 0;
        cumulus_c(ii) = 0;
        shallow_c(ii) = 0;
      }
    }
  }

  for (int ii = 1; ii <= n; ++ii) {
    const int i = index_i(ii), j = index_j(ii);
    cumulus(i, j) = cumulus_c(ii);
    l_shallow(i, j) = shallow_c(ii);
    if (l_shallow(i, j) && entrain_coef(i, j) > zero) entrain_coef(i, j) = -99.0;
  }

  if (forced_cu >= on || bl_res_inv != off) {
    for (int ii = 1; ii <= n; ++ii) {
      const int i = index_i(ii), j = index_j(ii);
      if (cumulus(i, j)) {
        dzh(i, j) = cv_run_mod::rmdi;
      } else {
        ntml(i, j) = ntml_save(ii);
        zh(i, j) = zh_save(ii);
        if (ntml(i, j) > mbl) {
          ntml(i, j) = mbl;
          zh(i, j) = z_half_c(ii, mbl + 1);
        }
        dzh(i, j) = fmin2(zh(i, j), zh_itop_c(ii) - zh(i, j));
      }
      if (dzh(i, j) > zero) zh_itop_c(ii) = zh(i, j) + dzh(i, j);
      else zh_itop_c(ii) = zh(i, j) + 300.0;
      int k = ntml(i, j) + 1;
      ntinv_c(ii) = k;
      while (z_half_c(ii, k + 1) < zh_itop_c(ii) && k < model_levels - 1) {
        ntinv_c(ii) = k + 1;
        k = k + 1;
      }
      k = ntinv_c(ii);
      const double dz = z_full_c(ii, k + 1) - z_full_c(ii, k);
      qcl_inv_top(i, j) = ql_parc_c(ii, k) + (zh_itop_c(ii) - z_full_c(ii, k)) * (ql_parc_c(ii, k + 1) - ql_parc_c(ii, k)) / dz;
    }
  }
}

}  // namespace lfric::physics
