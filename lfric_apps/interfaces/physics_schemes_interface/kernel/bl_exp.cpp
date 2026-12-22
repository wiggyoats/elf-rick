// bl_exp_kernel_mod (lfric_atm), ported bit for bit: interface to the explicit UM boundary layer.
#include <algorithm>
#include "interfaces/physics_schemes_interface/kernel/bl_exp.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <stdexcept>

#include "support/column_chunks.hpp"
#include "support/device_physics.hpp"
#include "support/fortran.hpp"
#include "support/kcap.hpp"
#include "jules/host/stochastic_physics_run_mod.hpp"
#include "jules/modules/jules_surface_mod.hpp"
#include "science/physics_schemes/um/atmos_physics2_save_restore.hpp"
#include "science/physics_schemes/um/bdy_expl2.hpp"
#include "science/physics_schemes/um/buoy_tq.hpp"
#include "science/physics_schemes/um/conv_diag-6a.hpp"
#include "support/farray.hpp"
#include "science/physics_schemes/um/modules/bl_diags_mod.hpp"
#include "science/physics_schemes/um/modules/bl_option_mod.hpp"
#include "science/physics_schemes/um/modules/cderived_mod.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/cv_run_mod.hpp"
#include "science/physics_schemes/um/modules/extrusion_config_mod.hpp"
#include "science/physics_schemes/um/modules/gen_phys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/level_heights_mod.hpp"
#include "science/physics_schemes/um/modules/mixing_config_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/timestep_mod.hpp"
#include "science/physics_schemes/um/modules/tuning_segments_mod.hpp"
#include "science/physics_schemes/um/modules/turb_diff_mod.hpp"
#ifdef KOKKOS_ENABLE_CUDA
#include "science/physics_schemes/um/bl_device_gen.hpp"
#endif

namespace lfric::physics {

namespace {

// imp_mix (UM): the implicit tridiagonal solve for a tracer's boundary-layer mixing. Columns 1..n, levels
// 1..bl_levels; r_theta_levels from level 0.
void imp_mix(const int n, const int bl_levels, A2<double>& dtrdz, A2<double>& r_theta_levels,
             A2<double>& r_rho_levels, A2<double>& gamma_rhokh_rdz, A1<double>& gamma_rhok_dep,
             A2<double>& f_field, A1<double>& surf_dep_flux, A2<double>& field) {
  const int blm1 = bl_levels - 1;
  A2<double> af(1, n, 1, bl_levels), d_field(1, n, 1, bl_levels);
  for (int k = 2; k <= bl_levels; ++k)
    for (int i = 1; i <= n; ++i) {
      const double r_sq = r_rho_levels(i, k) * r_rho_levels(i, k);
      gamma_rhokh_rdz(i, k) = r_sq * gamma_rhokh_rdz(i, k);
      f_field(i, k) = r_sq * f_field(i, k);
    }
  for (int i = 1; i <= n; ++i) {
    const double r_sq = r_theta_levels(i, 0) * r_theta_levels(i, 0);
    gamma_rhok_dep(i) = r_sq * gamma_rhok_dep(i);
    f_field(i, 1) = r_sq * f_field(i, 1);
    surf_dep_flux(i) = r_sq * surf_dep_flux(i);
    d_field(i, 1) = -dtrdz(i, 1) * (f_field(i, 2) - f_field(i, 1) - surf_dep_flux(i));
    const double cf = -dtrdz(i, 1) * gamma_rhok_dep(i);
    af(i, 1) = -dtrdz(i, 1) * gamma_rhokh_rdz(i, 2);
    const double rbf = 1.0 / (1.0 - af(i, 1) - cf);
    d_field(i, 1) = rbf * d_field(i, 1);
    af(i, 1) = rbf * af(i, 1);
  }
  for (int k = 2; k <= blm1; ++k)
    for (int i = 1; i <= n; ++i) {
      d_field(i, k) = -dtrdz(i, k) * (f_field(i, k + 1) - f_field(i, k));
      af(i, k) = -dtrdz(i, k) * gamma_rhokh_rdz(i, k + 1);
      const double cf = -dtrdz(i, k) * gamma_rhokh_rdz(i, k);
      const double rbf = 1.0 / (1.0 - af(i, k) - cf * (1.0 + af(i, k - 1)));
      d_field(i, k) = rbf * (d_field(i, k) - cf * d_field(i, k - 1));
      af(i, k) = rbf * af(i, k);
    }
  for (int i = 1; i <= n; ++i) {
    d_field(i, bl_levels) = dtrdz(i, bl_levels) * f_field(i, bl_levels);
    const double cf = -dtrdz(i, bl_levels) * gamma_rhokh_rdz(i, bl_levels);
    const double rbf = 1.0 / (1.0 - cf * (1.0 + af(i, blm1)));
    d_field(i, bl_levels) = rbf * (d_field(i, bl_levels) - cf * d_field(i, blm1));
    field(i, bl_levels) = field(i, bl_levels) + d_field(i, bl_levels);
  }
  for (int k = blm1; k >= 1; --k)
    for (int i = 1; i <= n; ++i) {
      d_field(i, k) = d_field(i, k) - af(i, k) * d_field(i, k + 1);
      field(i, k) = field(i, k) + d_field(i, k);
    }
  for (int k = 1; k <= bl_levels; ++k) {
    if (k > 1) {
      for (int i = 1; i <= n; ++i) {
        const double rr_sq = 1.0 / (r_rho_levels(i, k) * r_rho_levels(i, k));
        gamma_rhokh_rdz(i, k) = rr_sq * gamma_rhokh_rdz(i, k);
        f_field(i, k) = rr_sq * f_field(i, k);
        f_field(i, k) = f_field(i, k) - gamma_rhokh_rdz(i, k) * (d_field(i, k) - d_field(i, k - 1));
      }
    } else {
      for (int i = 1; i <= n; ++i) {
        const double rr_sq = 1.0 / (r_theta_levels(i, 0) * r_theta_levels(i, 0));
        gamma_rhok_dep(i) = rr_sq * gamma_rhok_dep(i);
        f_field(i, 1) = rr_sq * f_field(i, 1);
        surf_dep_flux(i) = rr_sq * surf_dep_flux(i);
        surf_dep_flux(i) = surf_dep_flux(i) - gamma_rhok_dep(i) * d_field(i, 1);
      }
    }
  }
}

// The jump of a field across the inversion at level kinv (tr_mix's dfield_sml and dfield_dsc).
double tr_mix_inversion_jump(A2<double>& field, A2<double>& z_uv, const int i, const int k,
                             const double zinv) {
  const double dzlkp1 = z_uv(i, k + 2) - z_uv(i, k + 1);
  const double dz_disc = z_uv(i, k + 2) - zinv;
  if (dz_disc / dzlkp1 > 0.1) {
    double d = (field(i, k + 1) - field(i, k)) * dzlkp1 / dz_disc;
    if (field(i, k + 2) > field(i, k + 1) && field(i, k + 1) > field(i, k)) {
      d = fmin2(field(i, k + 2) - field(i, k), d);
    } else if (field(i, k + 2) < field(i, k + 1) && field(i, k + 1) < field(i, k)) {
      d = fmax2(field(i, k + 2) - field(i, k), d);
    } else {
      d = field(i, k + 1) - field(i, k);
    }
    return d;
  }
  return field(i, k + 2) - field(i, k);
}

// tr_mix (UM): boundary-layer mixing of a tracer, with the entrainment fluxes at the inversions; gamma_in as
// alpha_cd. rhokh_rdz from level 2, surf_em and res_factor zero (as bl_exp calls it for w).
void tr_mix(const int n, const int bl_levels, A2<double>& r_theta_levels, A2<double>& r_rho_levels,
            A2<double>& rhokh_rdz, A1<double>& rhokh_1, A2<double>& dtrdz, A1<int>& kent,
            A2<double>& we_lim, A2<double>& t_frac, A2<double>& zrzi, A1<int>& kent_dsc,
            A2<double>& we_lim_dsc, A2<double>& t_frac_dsc, A2<double>& zrzi_dsc,
            A1<double>& zhnl, A1<double>& zhsc, A2<double>& z_uv, A2<double>& field,
            A2<double>& f_field, A1<double>& surf_dep_flux) {
  constexpr double smallp = std::numeric_limits<double>::min();  // tiny(one)
  const auto gamma_in = [](const int k) { return bl_option_mod::alpha_cd(k); };
  A1<double> rhok_dep(1, n), dfield_sml(1, n), dfield_dsc(1, n, 0.0);
  A2<double> gamma_rhokh_rdz(1, n, 2, bl_levels);
  for (int k = 1; k <= bl_levels; ++k) {
    if (k > 1) {
      for (int i = 1; i <= n; ++i) {
        gamma_rhokh_rdz(i, k) = gamma_in(k) * rhokh_rdz(i, k);
        f_field(i, k) = -rhokh_rdz(i, k) * (field(i, k) - field(i, k - 1));
      }
    } else {
      for (int i = 1; i <= n; ++i) {
        f_field(i, 1) = 0.0;  // surf_em
        rhok_dep(i) = 0.0 * rhokh_1(i);  // res_factor
        surf_dep_flux(i) = -rhok_dep(i) * field(i, 1);
        rhok_dep(i) = gamma_in(1) * rhok_dep(i);
      }
    }
  }
  for (int i = 1; i <= n; ++i) {
    const int k = kent(i) - 1;
    dfield_sml(i) = k == bl_levels - 1 ? field(i, k + 1) - field(i, k)
                                        : tr_mix_inversion_jump(field, z_uv, i, k, zhnl(i));
  }
  for (int i = 1; i <= n; ++i) {
    const int k = kent_dsc(i) - 1;
    if (k == bl_levels - 1)
      dfield_dsc(i) = field(i, k + 1) - field(i, k);
    else if (kent_dsc(i) > 2)
      dfield_dsc(i) = tr_mix_inversion_jump(field, z_uv, i, k, zhsc(i));
  }
  for (int ient = 1; ient <= 3; ++ient) {
    for (int i = 1; i <= n; ++i) {
      const int k = kent(i) - 2 + ient;
      if (k > 1 && k <= bl_levels && t_frac(i, ient) > 0.0) {
        if (std::fabs(field(i, k) - field(i, k - 1)) >= smallp) {
          double dfield_inv = dfield_sml(i);
          if (dfield_sml(i) / (field(i, k) - field(i, k - 1)) < 0.0) dfield_inv = field(i, k) - field(i, k - 1);
          double f_field_ent = t_frac(i, ient) *
                               (f_field(i, 1) - (we_lim(i, ient) * dfield_inv + f_field(i, 1)) * zrzi(i, ient));
          if (f_field_ent / (field(i, k) - field(i, k - 1)) > 0.0)
            f_field_ent = -t_frac(i, ient) * we_lim(i, ient) * dfield_inv * zrzi(i, ient);
          const int km1 = k - 1 > 2 ? k - 1 : 2;
          gamma_rhokh_rdz(i, k) = gamma_rhokh_rdz(i, k) +
                                  fmin2(-gamma_in(k) * f_field_ent / (field(i, k) - field(i, k - 1)),
                                        10.0 * gamma_rhokh_rdz(i, km1));
          f_field(i, k) = -(gamma_rhokh_rdz(i, k) / gamma_in(k)) * (field(i, k) - field(i, k - 1));
        }
      }
    }
    for (int i = 1; i <= n; ++i) {
      const int k = kent_dsc(i) - 2 + ient;
      if (kent_dsc(i) >= 3 && k <= bl_levels) {
        if (t_frac_dsc(i, ient) > 0.0 && std::fabs(field(i, k) - field(i, k - 1)) >= smallp) {
          double dfield_inv = dfield_dsc(i);
          if (dfield_dsc(i) / (field(i, k) - field(i, k - 1)) < 0.0) dfield_inv = field(i, k) - field(i, k - 1);
          const double f_field_ent = -t_frac_dsc(i, ient) * we_lim_dsc(i, ient) * dfield_inv * zrzi_dsc(i, ient);
          const int km1 = k - 1 > 2 ? k - 1 : 2;
          gamma_rhokh_rdz(i, k) = gamma_rhokh_rdz(i, k) +
                                  fmin2(-gamma_in(k) * f_field_ent / (field(i, k) - field(i, k - 1)),
                                        10.0 * gamma_rhokh_rdz(i, km1));
          f_field(i, k) = -(gamma_rhokh_rdz(i, k) / gamma_in(k)) * (field(i, k) - field(i, k - 1));
        }
      }
    }
  }
  imp_mix(n, bl_levels, dtrdz, r_theta_levels, r_rho_levels, gamma_rhokh_rdz, rhok_dep, f_field, surf_dep_flux,
          field);
}

}  // namespace

void bl_exp_code(int32_t nlayers,
    int32_t seg_len,
    double* theta_in_wth,
    double* rho_in_w3,
    double* rho_in_wth,
    double* wetrho_in_wth,
    double* exner_in_w3,
    double* exner_in_wth,
    double* u_in_w3,
    double* v_in_w3,
    double* w_in_wth,
    double* velocity_w2v,
    double* m_v_n,
    double* m_cl_n,
    double* m_ci_n,
    double* height_w3,
    double* height_wth,
    double* dz_wth,
    double* rdz_w3,
    double* dtrdz_wth,
    double* shear,
    double* delta,
    double* max_diff_smag,
    double* zh_2d,
    int32_t* ntml_2d,
    int32_t* cumulus_2d,
    double* tile_fraction,
    double* sd_orog_2d,
    double* peak_to_trough_orog,
    double* silhouette_area_orog,
    double* tile_temperature,
    double* rhostar_2d,
    double* recip_l_mo_sea_2d,
    double* t1_sd_2d,
    double* q1_sd_2d,
    double* dtl_mphys,
    double* dmt_mphys,
    double* sw_heating_rate,
    double* lw_heating_rate,
    double* cf_bulk,
    double* cf_liquid,
    double* rh_crit,
    double* tnuc,
    double* tnuc_nlcl,
    double* dsldzm,
    double* mix_len_bm,
    double* wvar,
    double* visc_m_blend,
    double* visc_h_blend,
    double* dw_bl,
    double* rhokm_bl,
    double* surf_interp,
    double* rhokh_bl,
    double* tke_bl,
    double* ngstress_bl,
    double* bq_bl,
    double* bt_bl,
    double* moist_flux_bl,
    double* heat_flux_bl,
    double* dtrdz_tq_bl,
    double* fd_taux,
    double* fd_tauy,
    double* sea_u_current,
    double* sea_v_current,
    double* lmix_bl,
    double* gradrinr,
    double* z0m_eff,
    double* ustar,
    double* zh_nonloc,
    double* zhsc_2d,
    double* z_lcl,
    double* inv_depth,
    double* qcl_at_inv_top,
    int32_t* shallow_flag,
    double* uw0_flux,
    double* vw0_flux,
    double* lcl_height,
    double* parcel_top,
    int32_t* level_parcel_top,
    double* wstar_2d,
    double* thv_flux,
    double* parcel_buoyancy,
    double* qsat_at_lcl,
    double* bl_weight_1dbl,
    int32_t* bl_type_ind,
    int32_t* level_ent,
    int32_t* level_ent_dsc,
    double* ent_we_lim,
    double* ent_t_frac,
    double* ent_zrzi,
    double* ent_we_lim_dsc,
    double* ent_t_frac_dsc,
    double* ent_zrzi_dsc,
    double* zht,
    double* oblen,
    double* cape_undilute_2d,
    int32_t ndf_wth,
    int32_t undf_wth,
    const int32_t* map_wth,
    int32_t ndf_w3,
    int32_t undf_w3,
    const int32_t* map_w3,
    int32_t ndf_2d,
    int32_t undf_2d,
    const int32_t* map_2d,
    int32_t ndf_tile,
    int32_t undf_tile,
    const int32_t* map_tile,
    int32_t ndf_surf,
    int32_t undf_surf,
    const int32_t* map_surf,
    int32_t ndf_bl,
    int32_t undf_bl,
    const int32_t* map_bl,
    int32_t ndf_ent,
    int32_t undf_ent,
    const int32_t* map_ent) {
  using namespace planet_constants_mod;
  (void)undf_wth; (void)undf_w3; (void)undf_2d; (void)undf_tile; (void)undf_surf; (void)undf_bl; (void)undf_ent;
  (void)ndf_2d; (void)ndf_tile; (void)ndf_bl; (void)ndf_ent; (void)map_tile; (void)tile_fraction; (void)tile_temperature;

  const int nl = nlayers;
  const int n = seg_len;
  const int bl_levels = nlsizes_namelist_mod::bl_levels;
  const double timestep = timestep_mod::timestep;
  const double lcrcp_bl = lcrcp, lsrcp_bl = lsrcp;
  const double kappa_u = kappa;
  const double planet_radius = extrusion_config_mod::planet_radius;

  auto MWTH = [&](int i) { return map_wth[(i - 1) * ndf_wth]; };
  auto MW3 = [&](int i) { return map_w3[(i - 1) * ndf_w3]; };
  auto M2D = [&](int i) { return map_2d[(i - 1) * ndf_2d]; };
  auto MSURF = [&](int i) { return map_surf[(i - 1) * ndf_surf]; };
  auto MBL = [&](int i) { return map_bl[(i - 1) * ndf_bl]; };
  auto MENT = [&](int i) { return map_ent[(i - 1) * ndf_ent]; };
  // Fortran field(map(1) + k) is field[map - 1 + k]
  auto WTH = [&](double* f, int i, int k) -> double& { return f[MWTH(i) - 1 + k]; };
  auto W3 = [&](double* f, int i, int k) -> double& { return f[MW3(i) - 1 + k]; };
  auto D2 = [&](double* f, int i) -> double& { return f[M2D(i) - 1]; };
  auto I2 = [&](int32_t* f, int i) -> int32_t& { return f[M2D(i) - 1]; };

  if (bl_option_mod::l_use_surf_in_ri) throw std::runtime_error("bl_exp: l_use_surf_in_ri not ported");
  if (cv_run_mod::cldbase_opt_dp == 3 || cv_run_mod::cldbase_opt_md == 3) throw std::runtime_error("bl_exp: L_cape_opt not ported");
  if (zht || oblen || cape_undilute_2d) throw std::runtime_error("bl_exp: zht/oblen/cape_undilute diagnostics not ported");

  A2<double> rho_dry(1, n, 1, nl), z_rho(1, n, 1, nl), z_theta(1, n, 1, nl), bulk_cloud_fraction(1, n, 1, nl),
      rho_wet_tq(1, n, 1, nl), u_p(1, n, 1, nl), v_p(1, n, 1, nl), rhcpt(1, n, 1, nl), theta(1, n, 1, nl),
      p_rho_levels(1, n, 1, nl), exner_rho_levels(1, n, 1, nl), tgrad_bm(1, n, 1, nl), mix_len_tmp(1, n, 1, nl),
      exner_theta_levels(1, n, 1, nl), bulk_cf_conv(1, n, 1, nl), qcf_conv(1, n, 1, nl), visc_h(1, n, 1, nl),
      visc_m(1, n, 1, nl), rneutml_sq(1, n, 1, nl), r_rho_levels(1, n, 1, nl), rho_wet(1, n, 1, nl);
  A2<double> fqw(1, n, 1, bl_levels), ftl(1, n, 1, bl_levels), rhokh(1, n, 1, bl_levels), bq_gb(1, n, 1, bl_levels),
      bt_gb(1, n, 1, bl_levels), dtrdz_charney_grid(1, n, 1, bl_levels), rdz_charney_grid(1, n, 1, bl_levels),
      temperature(1, n, 1, bl_levels), rho_mix_tq(1, n, 1, bl_levels), dzl_charney(1, n, 1, bl_levels),
      qw(1, n, 1, bl_levels), tl(1, n, 1, bl_levels), bt(1, n, 1, bl_levels), bq(1, n, 1, bl_levels),
      bt_cld(1, n, 1, bl_levels), bq_cld(1, n, 1, bl_levels), a_qs(1, n, 1, bl_levels), a_dqsdt(1, n, 1, bl_levels),
      dqsdt(1, n, 1, bl_levels), rhokm(1, n, 1, bl_levels), rdz(1, n, 1, bl_levels);
  A2<double> tau_fd_x(1, n, 1, bl_levels, 0.0), tau_fd_y(1, n, 1, bl_levels, 0.0);
  A2<double> bl_w_var(1, n, 2, nl + 1), f_ngstress(1, n, 2, bl_levels);
  A2<double> p_theta_levels(1, n, 0, nl), etadot(1, n, 0, nl), w(1, n, 0, nl), q(1, n, 0, nl), qcl(1, n, 0, nl),
      qcf(1, n, 0, nl), r_theta_levels(1, n, 0, nl);
  A3<double> rad_hr(1, n, 1, 2, 1, bl_levels), micro_tends(1, n, 1, 2, 1, bl_levels);
  A1<double> p_star(1, n), tstar(1, n), zh_prev(1, n), zlcl(1, n), zhpar(1, n), zh(1, n), dzh(1, n), wstar(1, n),
      wthvs(1, n), u_0_p(1, n), v_0_p(1, n), zlcl_uv(1, n), qsat_lcl(1, n), delthvu(1, n), bl_type_1(1, n),
      bl_type_2(1, n), bl_type_3(1, n), bl_type_4(1, n), bl_type_5(1, n), bl_type_6(1, n), bl_type_7(1, n), uw0(1, n),
      vw0(1, n), zhnl(1, n), rhostar(1, n), recip_l_mo_sea(1, n), flandg(1, n), t1_sd(1, n), q1_sd(1, n),
      qcl_inv_top(1, n), fb_surf(1, n), rib_gb(1, n), z0m_eff_gb(1, n), zhsc(1, n), ustargbm(1, n), max_diff(1, n),
      delta_smag(1, n), ql_ad(1, n), cin_undilute(1, n), cape_undilute(1, n), entrain_coef(1, n), shallowc(1, n),
      cu_over_orog(1, n), ustar_in(1, n);
  A2<double> we_lim(1, n, 1, 3), t_frac(1, n, 1, 3), zrzi(1, n, 1, 3), we_lim_dsc(1, n, 1, 3), t_frac_dsc(1, n, 1, 3),
      zrzi_dsc(1, n, 1, 3);
  A1<int> ntml_l(1, n), ntpar(1, n), kent(1, n), kent_dsc(1, n), cumulus_l(1, n), l_shallow(1, n), l_congestus(1, n),
      l_congestus2(1, n), conv_type(1, n), nlcl(1, n), ntdsc(1, n), nbdsc(1, n);

  int land_field = 0;
  for (int i = 1; i <= n; ++i) {
    flandg(i) = surf_interp[MSURF(i) - 1 + 0];
    if (flandg(i) > 0.0) land_field = land_field + 1;
    fb_surf(i) = surf_interp[MSURF(i) - 1 + 6];
  }
  A1<int> land_index(1, land_field > 0 ? land_field : 1);
  {
    int l = 0;
    for (int i = 1; i <= n; ++i)
      if (flandg(i) > 0.0) {
        l = l + 1;
        land_index(l) = i;
      }
  }
  A1<double> sd_orog(1, land_field > 0 ? land_field : 1), ho2r2_orog_gb(1, land_field > 0 ? land_field : 1),
      sil_orog_land_gb(1, land_field > 0 ? land_field : 1);
  for (int l = 1; l <= land_field; ++l) {
    sd_orog(l) = D2(sd_orog_2d, land_index(l));
    ho2r2_orog_gb(l) = D2(peak_to_trough_orog, land_index(l));
    sil_orog_land_gb(l) = D2(silhouette_area_orog, land_index(l));
  }

  for (int i = 1; i <= n; ++i) {
    ustargbm(i) = D2(ustar, i);
    rhostar(i) = D2(rhostar_2d, i);
    recip_l_mo_sea(i) = D2(recip_l_mo_sea_2d, i);
    rib_gb(i) = gradrinr[MWTH(i) - 1];
    z0m_eff_gb(i) = D2(z0m_eff, i);
    ftl(i, 1) = heat_flux_bl[MW3(i) - 1];
    fqw(i, 1) = moist_flux_bl[MW3(i) - 1];
    rhokh(i, 1) = rhokh_bl[MW3(i) - 1];
    rhokm(i, 1) = rhokm_bl[MWTH(i) - 1];
    t1_sd(i) = D2(t1_sd_2d, i);
    q1_sd(i) = D2(q1_sd_2d, i);
  }

  for (int i = 1; i <= n; ++i) {
    for (int k = 0; k <= nl; ++k) {
      w(i, k) = WTH(w_in_wth, i, k);
      r_theta_levels(i, k) = WTH(height_wth, i, k) + planet_radius;
      p_theta_levels(i, k) = p_zero * frpow(WTH(exner_in_wth, i, k), 1.0 / kappa_u);
    }
    for (int k = 1; k <= nl; ++k) {
      exner_theta_levels(i, k) = WTH(exner_in_wth, i, k);
      theta(i, k) = WTH(theta_in_wth, i, k);
      rho_wet_tq(i, k) = WTH(wetrho_in_wth, i, k);
      rho_dry(i, k) = W3(rho_in_w3, i, k - 1);
      p_rho_levels(i, k) = p_zero * frpow(W3(exner_in_w3, i, k - 1), 1.0 / kappa_u);
      exner_rho_levels(i, k) = W3(exner_in_w3, i, k - 1);
      u_p(i, k) = W3(u_in_w3, i, k - 1);
      v_p(i, k) = W3(v_in_w3, i, k - 1);
      r_rho_levels(i, k) = W3(height_w3, i, k - 1) + planet_radius;
      z_rho(i, k) = W3(height_w3, i, k - 1) - WTH(height_wth, i, 0);
      z_theta(i, k) = WTH(height_wth, i, k) - WTH(height_wth, i, 0);
      q(i, k) = WTH(m_v_n, i, k);
      qcl(i, k) = WTH(m_cl_n, i, k);
      qcf_conv(i, k) = WTH(m_ci_n, i, k);
      bulk_cf_conv(i, k) = WTH(cf_bulk, i, k);
    }
  }
  if (bl_option_mod::l_noice_in_turb) {
    for (int i = 1; i <= n; ++i)
      for (int k = 1; k <= nl; ++k) {
        qcf(i, k) = 0.0;
        bulk_cloud_fraction(i, k) = WTH(cf_liquid, i, k);
      }
  } else {
    for (int i = 1; i <= n; ++i)
      for (int k = 1; k <= nl; ++k) {
        qcf(i, k) = WTH(m_ci_n, i, k);
        bulk_cloud_fraction(i, k) = WTH(cf_bulk, i, k);
      }
  }

  for (int i = 1; i <= n; ++i) {
    p_star(i) = p_theta_levels(i, 0);
    for (int k = 1; k <= nl; ++k) etadot(i, k) = WTH(velocity_w2v, i, k) / z_theta(i, nl);
  }
  for (int i = 1; i <= n; ++i) {
    u_0_p(i) = D2(sea_u_current, i);
    v_0_p(i) = D2(sea_v_current, i);
  }
  for (int i = 1; i <= n; ++i) {
    zh(i) = D2(zh_2d, i);
    zh_prev(i) = zh(i);
  }
  for (int i = 1; i <= n; ++i)
    for (int k = 1; k <= bl_levels; ++k) {
      micro_tends(i, 1, k) = WTH(dtl_mphys, i, k) / timestep;
      micro_tends(i, 2, k) = WTH(dmt_mphys, i, k) / timestep;
      rad_hr(i, 1, k) = WTH(lw_heating_rate, i, k);
      rad_hr(i, 2, k) = WTH(sw_heating_rate, i, k);
      temperature(i, k) = theta(i, k) * exner_theta_levels(i, k);
      tl(i, k) = temperature(i, k) - lcrcp_bl * qcl(i, k) - lsrcp_bl * qcf(i, k);
      qw(i, k) = q(i, k) + qcl(i, k) + qcf(i, k);
    }

  BLDiag BL_diag;
  BL_diag.l_tke = true;
  BL_diag.l_elm3d = true;
  BL_diag.l_gradrich = true;
  BL_diag.tke = A2<double>(1, n, 1, bl_levels, 0.0);
  BL_diag.l_weight1d = true;
  BL_diag.weight1d = A2<double>(1, n, 1, bl_levels, 0.0);
  BL_diag.elm3d = A2<double>(1, n, 1, bl_levels, 0.0);
  BL_diag.gradrich = A2<double>(1, n, 1, bl_levels, 0.0);

  for (int i = 1; i <= n; ++i) {
    dzl_charney(i, 1) = 2.0 * z_theta(i, 1);
    for (int k = 2; k <= bl_levels; ++k) {
      dzl_charney(i, k) = WTH(dz_wth, i, k);
      rdz(i, k) = 1.0 / WTH(dz_wth, i, k - 1);
    }
    for (int k = 1; k <= bl_levels; ++k) {
      rdz_charney_grid(i, k) = W3(rdz_w3, i, k - 1);
      rho_mix_tq(i, k) = WTH(rho_in_wth, i, k);
      dtrdz_charney_grid(i, k) = WTH(dtrdz_wth, i, k) / rho_mix_tq(i, k);
    }
  }

  buoy_tq(n, bl_levels, p_theta_levels, temperature, q, qcf, qcl, bulk_cloud_fraction, bt, bq, bt_cld, bq_cld, bt_gb,
          bq_gb, a_qs, a_dqsdt, dqsdt);

  // ap2_init_conv_diag (L_cape_opt false)
  A1<double> w_max(1, n);
  ap2_init_conv_diag(n, ntml_l, ntpar, nlcl, cumulus_l, l_shallow, delthvu, ql_ad, zhpar, dzh, qcl_inv_top, zlcl,
                     zlcl_uv, conv_type, w_max);
  for (int i = 1; i <= n; ++i) qsat_lcl(i) = 0.0;

  auto v3 = [&](A2<double>& a, int lo3) { return V3<double>{a.v.data(), a.lo1, a.n1, 1, 1, lo3}; };
  // arguments that Fortran passes as a(1,1): the element at level 1
  V3<double> ptheta1{&p_theta_levels(1, 1), 1, n, 1, 1, 1};
  V3<double> q1{&q(1, 1), 1, n, 1, 1, 1};
  V3<double> qcl1{&qcl(1, 1), 1, n, 1, 1, 1};
  V3<double> wcopy{w.v.data(), 1, n, 1, 1, 0};
  V3<double> rthl{r_theta_levels.v.data(), 1, n, 1, 1, 0};
  conv_diag_6a(n, bl_levels, v3(p_rho_levels, 1), ptheta1, v3(exner_rho_levels, 1), v3(rho_wet_tq, 1), v3(z_theta, 1),
               v3(z_rho, 1), rthl, v3(qcf_conv, 1), qcl1, v3(bulk_cf_conv, 1), V2<double>{p_star.v.data(), 1, n, 1}, q1,
               v3(theta, 1), v3(exner_theta_levels, 1), flandg, wcopy, fb_surf, ustargbm, zh, zhpar, dzh, qcl_inv_top, zlcl,
               zlcl_uv, delthvu, ql_ad, ntml_l, ntpar, nlcl, cumulus_l, l_shallow, l_congestus, l_congestus2, conv_type,
               cin_undilute, cape_undilute, entrain_coef, qsat_lcl);
  // prog_tnuc: conv_diag's tnuc_nlcl, the nucleation temperature at the lifting condensation level
  if (mphys_inputs_mod::l_progn_tnuc)
    for (int i = 1; i <= n; ++i) D2(tnuc_nlcl, i) = WTH(tnuc, i, nlcl(i));

  if (mixing_config_mod::smagorinsky) {
    for (int i = 1; i <= n; ++i) {
      delta_smag(i) = WTH(delta, i, 0);
      max_diff(i) = WTH(max_diff_smag, i, 0);
      for (int k = 1; k <= nl; ++k) {
        visc_m(i, k) = WTH(shear, i, k);
        visc_h(i, k) = WTH(shear, i, k);
      }
    }
  }

  bdy_expl2(n, bl_levels, land_field, land_index, p_theta_levels, r_theta_levels, u_p, v_p, u_0_p, v_0_p, rho_dry,
            rho_wet_tq, rho_mix_tq, dzl_charney, rdz, rdz_charney_grid, z_theta, z_rho, rhostar, bt, bq, bt_cld, bq_cld,
            bt_gb, bq_gb, a_qs, a_dqsdt, dqsdt, recip_l_mo_sea, flandg, rib_gb, sil_orog_land_gb, z0m_eff_gb,
            bulk_cloud_fraction, q, qcf, qcl, temperature, qw, tl, rad_hr, micro_tends, fb_surf, ustargbm, p_star, tstar,
            zh_prev, zhpar, zlcl, ho2r2_orog_gb, sd_orog, delta_smag, max_diff, rneutml_sq, visc_m, visc_h, BL_diag, zh,
            dzh, ntml_l, ntpar, l_shallow, cumulus_l, fqw, ftl, rhokh, rhokm, w, etadot, t1_sd, q1_sd, tau_fd_x,
            tau_fd_y, f_ngstress, zhnl, shallowc, cu_over_orog, bl_type_1, bl_type_2, bl_type_3, bl_type_4, bl_type_5,
            bl_type_6, bl_type_7, bl_w_var, kent, we_lim, t_frac, zrzi, kent_dsc, we_lim_dsc, t_frac_dsc, zrzi_dsc, zhsc,
            ntdsc, nbdsc, wstar, wthvs, uw0, vw0, rhcpt, tgrad_bm, mix_len_tmp);

  if (bl_option_mod::bl_mix_w) {
    // rhokm from theta levels to rho levels, as rhokh in bdy_expl2 (rhokm's k = 1 is the surface), over dz
    A2<double> rhokm_mix(1, n, 1, bl_levels), w_mixed(1, n, 1, bl_levels), w_flux(1, n, 1, bl_levels);
    A1<double> surf_dep_flux(1, n), rhokm_1(1, n);
    for (int i = 1; i <= n; ++i) rhokm_mix(i, 1) = rhokm(i, 1);
    for (int k = 2; k <= bl_levels - 1; ++k)
      for (int i = 1; i <= n; ++i) {
        const double weight1 = z_theta(i, k) - z_theta(i, k - 1);
        const double weight2 = z_theta(i, k) - z_rho(i, k);
        const double weight3 = z_rho(i, k) - z_theta(i, k - 1);
        rhokm_mix(i, k) = (weight3 / weight1) * rhokm(i, k + 1) + (weight2 / weight1) * rhokm(i, k);
        rhokm_mix(i, k) = rhokm_mix(i, k) * rdz_charney_grid(i, k);
      }
    {
      const int k = bl_levels;
      for (int i = 1; i <= n; ++i) {
        const double weight1 = z_theta(i, k) - z_theta(i, k - 1);
        const double weight2 = z_theta(i, k) - z_rho(i, k);
        rhokm_mix(i, k) = (weight2 / weight1) * rhokm(i, k);
        rhokm_mix(i, k) = rhokm_mix(i, k) * rdz_charney_grid(i, k);
      }
    }
    if (bl_option_mod::fullstress)
      for (int k = 1; k <= bl_levels; ++k)
        for (int i = 1; i <= n; ++i) rhokm_mix(i, k) = 2.0 * rhokm_mix(i, k);
    for (int k = 1; k <= bl_levels; ++k)
      for (int i = 1; i <= n; ++i) w_mixed(i, k) = w(i, k);
    for (int i = 1; i <= n; ++i) rhokm_1(i) = rhokm_mix(i, 1);
    tr_mix(n, bl_levels, r_theta_levels, r_rho_levels, rhokm_mix, rhokm_1, dtrdz_charney_grid, kent, we_lim, t_frac,
           zrzi, kent_dsc, we_lim_dsc, t_frac_dsc, zrzi_dsc, zhnl, zhsc, z_rho, w_mixed, w_flux, surf_dep_flux);
    for (int k = 1; k <= bl_levels; ++k)
      for (int i = 1; i <= n; ++i) WTH(dw_bl, i, k) = w_mixed(i, k) - w(i, k);
  }

  // update blended Smagorinsky diffusion coefficients only if using Smagorinsky scheme
  if (mixing_config_mod::smagorinsky) {
    for (int i = 1; i <= n; ++i) {
      WTH(visc_m_blend, i, 0) = visc_m(i, 1);
      WTH(visc_h_blend, i, 0) = visc_h(i, 1);
    }
    for (int k = 1; k <= bl_levels - 1; ++k)
      for (int i = 1; i <= n; ++i) {
        WTH(visc_m_blend, i, k) = visc_m(i, k);
        WTH(visc_h_blend, i, k) = visc_h(i, k);
      }
    for (int i = 1; i <= n; ++i) {
      WTH(visc_m_blend, i, bl_levels) = visc_m(i, bl_levels - 1);
      WTH(visc_h_blend, i, bl_levels) = visc_h(i, bl_levels - 1);
    }
    for (int k = bl_levels + 1; k <= nl; ++k)
      for (int i = 1; i <= n; ++i) {
        WTH(visc_m_blend, i, k) = 0.0;
        WTH(visc_h_blend, i, k) = 0.0;
      }
  }

  for (int i = 1; i <= n; ++i) surf_interp[MSURF(i) - 1 + 5] = zhnl(i);
  for (int k = 1; k <= bl_levels; ++k)
    for (int i = 1; i <= n; ++i) {
      WTH(bq_bl, i, k - 1) = bq_gb(i, k);
      WTH(bt_bl, i, k - 1) = bt_gb(i, k);
      WTH(dtrdz_tq_bl, i, k) = dtrdz_charney_grid(i, k);
    }
  for (int i = 1; i <= n; ++i) {
    I2(level_ent, i) = kent(i);
    I2(level_ent_dsc, i) = kent_dsc(i);
  }
  for (int k = 1; k <= 3; ++k)
    for (int i = 1; i <= n; ++i) {
      ent_we_lim[MENT(i) - 1 + k - 1] = we_lim(i, k);
      ent_t_frac[MENT(i) - 1 + k - 1] = t_frac(i, k);
      ent_zrzi[MENT(i) - 1 + k - 1] = zrzi(i, k);
      ent_we_lim_dsc[MENT(i) - 1 + k - 1] = we_lim_dsc(i, k);
      ent_t_frac_dsc[MENT(i) - 1 + k - 1] = t_frac_dsc(i, k);
      ent_zrzi_dsc[MENT(i) - 1 + k - 1] = zrzi_dsc(i, k);
    }

  if (jules_surface_mod::formdrag == jules_surface_mod::explicit_stress) {  // formdrag == dist_drag
  for (int k = 1; k <= bl_levels; ++k)
    for (int i = 1; i <= n; ++i) {
      W3(fd_taux, i, k - 1) = tau_fd_x(i, k);
      W3(fd_tauy, i, k - 1) = tau_fd_y(i, k);
    }
  for (int i = 1; i <= n; ++i)
    for (int k = bl_levels + 1; k <= nl; ++k) {
      W3(fd_taux, i, k - 1) = 0.0;
      W3(fd_tauy, i, k - 1) = 0.0;
    }
  }

  for (int i = 1; i <= n; ++i) gradrinr[MWTH(i) - 1] = rib_gb(i);
  for (int k = 2; k <= bl_levels; ++k)
    for (int i = 1; i <= n; ++i) {
      WTH(rhokm_bl, i, k - 1) = rhokm(i, k);
      W3(rhokh_bl, i, k - 1) = rhokh(i, k);
      W3(moist_flux_bl, i, k - 1) = fqw(i, k);
      W3(heat_flux_bl, i, k - 1) = ftl(i, k);
      WTH(gradrinr, i, k - 1) = BL_diag.gradrich(i, k);
      WTH(lmix_bl, i, k - 1) = BL_diag.elm3d(i, k);
      WTH(ngstress_bl, i, k - 1) = f_ngstress(i, k);
      WTH(tke_bl, i, k - 1) = BL_diag.tke(i, k);
    }

  for (int i = 1; i <= n; ++i) {
    D2(bl_weight_1dbl, i) = BL_diag.weight1d(i, 2);
    D2(zh_nonloc, i) = zhnl(i);
    D2(z_lcl, i) = zlcl(i);
    D2(inv_depth, i) = dzh(i);
    D2(qcl_at_inv_top, i) = qcl_inv_top(i);
    I2(shallow_flag, i) = l_shallow(i) ? 1 : 0;
    D2(uw0_flux, i) = uw0(i);
    D2(vw0_flux, i) = vw0(i);
    D2(lcl_height, i) = zlcl_uv(i);
    D2(parcel_top, i) = zhpar(i);
    I2(level_parcel_top, i) = ntpar(i);
    D2(wstar_2d, i) = wstar(i);
    D2(thv_flux, i) = wthvs(i);
    D2(parcel_buoyancy, i) = delthvu(i);
    D2(qsat_at_lcl, i) = qsat_lcl(i);
    bl_type_ind[MBL(i) - 1 + 0] = int32_t(bl_type_1(i));
    bl_type_ind[MBL(i) - 1 + 1] = int32_t(bl_type_2(i));
    bl_type_ind[MBL(i) - 1 + 2] = int32_t(bl_type_3(i));
    bl_type_ind[MBL(i) - 1 + 3] = int32_t(bl_type_4(i));
    bl_type_ind[MBL(i) - 1 + 4] = int32_t(bl_type_5(i));
    bl_type_ind[MBL(i) - 1 + 5] = int32_t(bl_type_6(i));
    bl_type_ind[MBL(i) - 1 + 6] = int32_t(bl_type_7(i));
  }

  for (int i = 1; i <= n; ++i) {
    D2(zh_2d, i) = zh(i);
    D2(zhsc_2d, i) = zhsc(i);
    I2(ntml_2d, i) = ntml_l(i);
    I2(cumulus_2d, i) = cumulus_l(i) ? 1 : 0;
  }

  // rh_crit_opt == tke (the group &cloud is absent, so rh_crit_opt = emdi, when cloud = 'none')
  if (cloud_inputs_mod::i_rhcpt == cloud_inputs_mod::rhcpt_tke_based) {
    for (int i = 1; i <= n; ++i) WTH(rh_crit, i, 0) = rhcpt(i, 1);
    for (int k = 1; k <= nl; ++k)
      for (int i = 1; i <= n; ++i) WTH(rh_crit, i, k) = rhcpt(i, k);
  }

  // scheme pc2 with bimodal initiation: bm_ez_opt subcrit
  const bool bimodal_cloud = cloud_inputs_mod::i_cld_vn == cloud_inputs_mod::i_cld_bimodal ||
                             (cloud_inputs_mod::i_cld_vn == cloud_inputs_mod::i_cld_pc2 &&
                              cloud_inputs_mod::i_pc2_init_method == 2);  // pc2_init_method_bimodal
  if (bimodal_cloud) {
    if (cloud_inputs_mod::i_bm_ez_opt == cloud_inputs_mod::i_bm_ez_entpar) {
      for (int k = 1; k <= nl; ++k)
        for (int i = 1; i <= n; ++i) WTH(mix_len_bm, i, k) = mix_len_tmp(i, k);
    } else {
      for (int k = 1; k <= nl; ++k)
        for (int i = 1; i <= n; ++i) WTH(dsldzm, i, k) = tgrad_bm(i, k);
    }
  }
  if (bimodal_cloud || mphys_inputs_mod::l_subgrid_qcl_mp)
    for (int k = 2; k <= nl + 1; ++k)
      for (int i = 1; i <= n; ++i) WTH(wvar, i, k - 1) = bl_w_var(i, k);
}

#ifdef KOKKOS_ENABLE_CUDA
namespace bl_exp_dev {

// One thread per column: the device copy of bl_exp_code (science/physics_schemes/um/bl_device_gen.hpp, generated from the
// host code) with seg_len = 1 and the maps offset to the column, the same call the host makes for a chunk of one column.
struct BlExpDevice {
  int32_t nlayers, first;
  double* theta_in_wth;
  double* rho_in_w3;
  double* rho_in_wth;
  double* wetrho_in_wth;
  double* exner_in_w3;
  double* exner_in_wth;
  double* u_in_w3;
  double* v_in_w3;
  double* w_in_wth;
  double* velocity_w2v;
  double* m_v_n;
  double* m_cl_n;
  double* m_ci_n;
  double* height_w3;
  double* height_wth;
  double* dz_wth;
  double* rdz_w3;
  double* dtrdz_wth;
  double* shear;
  double* delta;
  double* max_diff_smag;
  double* zh_2d;
  int32_t* ntml_2d;
  int32_t* cumulus_2d;
  double* tile_fraction;
  double* sd_orog_2d;
  double* peak_to_trough_orog;
  double* silhouette_area_orog;
  double* tile_temperature;
  double* rhostar_2d;
  double* recip_l_mo_sea_2d;
  double* t1_sd_2d;
  double* q1_sd_2d;
  double* dtl_mphys;
  double* dmt_mphys;
  double* sw_heating_rate;
  double* lw_heating_rate;
  double* cf_bulk;
  double* cf_liquid;
  double* rh_crit;
  double* tnuc;
  double* tnuc_nlcl;
  double* dsldzm;
  double* mix_len_bm;
  double* wvar;
  double* visc_m_blend;
  double* visc_h_blend;
  double* dw_bl;
  double* rhokm_bl;
  double* surf_interp;
  double* rhokh_bl;
  double* tke_bl;
  double* ngstress_bl;
  double* bq_bl;
  double* bt_bl;
  double* moist_flux_bl;
  double* heat_flux_bl;
  double* dtrdz_tq_bl;
  double* fd_taux;
  double* fd_tauy;
  double* sea_u_current;
  double* sea_v_current;
  double* lmix_bl;
  double* gradrinr;
  double* z0m_eff;
  double* ustar;
  double* zh_nonloc;
  double* zhsc_2d;
  double* z_lcl;
  double* inv_depth;
  double* qcl_at_inv_top;
  int32_t* shallow_flag;
  double* uw0_flux;
  double* vw0_flux;
  double* lcl_height;
  double* parcel_top;
  int32_t* level_parcel_top;
  double* wstar_2d;
  double* thv_flux;
  double* parcel_buoyancy;
  double* qsat_at_lcl;
  double* bl_weight_1dbl;
  int32_t* bl_type_ind;
  int32_t* level_ent;
  int32_t* level_ent_dsc;
  double* ent_we_lim;
  double* ent_t_frac;
  double* ent_zrzi;
  double* ent_we_lim_dsc;
  double* ent_t_frac_dsc;
  double* ent_zrzi_dsc;
  int32_t ndf_wth;
  int32_t undf_wth;
  const int32_t* map_wth;
  int32_t ndf_w3;
  int32_t undf_w3;
  const int32_t* map_w3;
  int32_t ndf_2d;
  int32_t undf_2d;
  const int32_t* map_2d;
  int32_t ndf_tile;
  int32_t undf_tile;
  const int32_t* map_tile;
  int32_t ndf_surf;
  int32_t undf_surf;
  const int32_t* map_surf;
  int32_t ndf_bl;
  int32_t undf_bl;
  const int32_t* map_bl;
  int32_t ndf_ent;
  int32_t undf_ent;
  const int32_t* map_ent;
  KOKKOS_INLINE_FUNCTION void operator()(const int c) const {
    const int32_t col = first + c;
    bdev::bl_exp_code(nlayers, 1,
                      theta_in_wth,
                      rho_in_w3,
                      rho_in_wth,
                      wetrho_in_wth,
                      exner_in_w3,
                      exner_in_wth,
                      u_in_w3,
                      v_in_w3,
                      w_in_wth,
                      velocity_w2v,
                      m_v_n,
                      m_cl_n,
                      m_ci_n,
                      height_w3,
                      height_wth,
                      dz_wth,
                      rdz_w3,
                      dtrdz_wth,
                      shear,
                      delta,
                      max_diff_smag,
                      zh_2d,
                      ntml_2d,
                      cumulus_2d,
                      tile_fraction,
                      sd_orog_2d,
                      peak_to_trough_orog,
                      silhouette_area_orog,
                      tile_temperature,
                      rhostar_2d,
                      recip_l_mo_sea_2d,
                      t1_sd_2d,
                      q1_sd_2d,
                      dtl_mphys,
                      dmt_mphys,
                      sw_heating_rate,
                      lw_heating_rate,
                      cf_bulk,
                      cf_liquid,
                      rh_crit,
                      tnuc,
                      tnuc_nlcl,
                      dsldzm,
                      mix_len_bm,
                      wvar,
                      visc_m_blend,
                      visc_h_blend,
                      dw_bl,
                      rhokm_bl,
                      surf_interp,
                      rhokh_bl,
                      tke_bl,
                      ngstress_bl,
                      bq_bl,
                      bt_bl,
                      moist_flux_bl,
                      heat_flux_bl,
                      dtrdz_tq_bl,
                      fd_taux,
                      fd_tauy,
                      sea_u_current,
                      sea_v_current,
                      lmix_bl,
                      gradrinr,
                      z0m_eff,
                      ustar,
                      zh_nonloc,
                      zhsc_2d,
                      z_lcl,
                      inv_depth,
                      qcl_at_inv_top,
                      shallow_flag,
                      uw0_flux,
                      vw0_flux,
                      lcl_height,
                      parcel_top,
                      level_parcel_top,
                      wstar_2d,
                      thv_flux,
                      parcel_buoyancy,
                      qsat_at_lcl,
                      bl_weight_1dbl,
                      bl_type_ind,
                      level_ent,
                      level_ent_dsc,
                      ent_we_lim,
                      ent_t_frac,
                      ent_zrzi,
                      ent_we_lim_dsc,
                      ent_t_frac_dsc,
                      ent_zrzi_dsc,
                      nullptr,
                      nullptr,
                      nullptr,
                      ndf_wth,
                      undf_wth,
                      map_wth + std::size_t(col) * ndf_wth,
                      ndf_w3,
                      undf_w3,
                      map_w3 + std::size_t(col) * ndf_w3,
                      ndf_2d,
                      undf_2d,
                      map_2d + std::size_t(col) * ndf_2d,
                      ndf_tile,
                      undf_tile,
                      map_tile + std::size_t(col) * ndf_tile,
                      ndf_surf,
                      undf_surf,
                      map_surf + std::size_t(col) * ndf_surf,
                      ndf_bl,
                      undf_bl,
                      map_bl + std::size_t(col) * ndf_bl,
                      ndf_ent,
                      undf_ent,
                      map_ent + std::size_t(col) * ndf_ent);
  }
};

}  // namespace bl_exp_dev

namespace {

// Bytes of arena per column thread (bl_exp_code keeps a few hundred work arrays of nlayers doubles).
std::size_t bl_exp_arena_bytes(const int nlayers) { return std::size_t(2400) * nlayers + 65536; }

// True when the options are ones the device copy runs. Each refusal of the host call tree ("... not ported") is a trap in the
// device copy, which would end the run with a bare "launch failed": those options go to the host code instead, which throws
// the refusal by name (or runs, where the refusal is only reached by some columns). A new refusal in one of the files of
// tools/gen_bl_device.py needs its condition here.
bool device_options_ok() {
  using namespace bl_option_mod;
  namespace ci = cloud_inputs_mod;
  namespace cv = cv_run_mod;
  // bl_exp_code; ex_coef's l_rp2 branch writes ritrans, a module variable
  if (l_use_surf_in_ri || cv::cldbase_opt_dp == 3 || cv::cldbase_opt_md == 3 || stochastic_physics_run_mod::l_rp2) return false;
  // buoy_tq, bdy_expl2, kmkhz_9c, lift_cond_lev, parcel_ascent
  if (!gen_phys_inputs_mod::l_mr_physics) return false;
  // bdy_expl2, ex_coef
  if (idyndiag != DynDiag_ZL_CuOnly || nl_bl_levels > nlsizes_namelist_mod::bl_levels) return false;
  if (local_fa != to_sharp_across_1km && local_fa != free_trop_layers && local_fa != smooth_to_bdys) return false;
  if (sg_orog_mixing != off && sg_orog_mixing != sg_shear && sg_orog_mixing != sg_shear_enh_lambda) return false;
  if (sbl_op != sharp_sea_mes_land && sbl_op != sharpest) return false;
  if (cbl_op != lem_conven) return false;
  if (ci::i_rhcpt != ci::rhcpt_tke_based && ci::i_rhcpt != ci::imdi_rhcpt && ci::i_rhcpt != ci::rhcpt_off) return false;
  if (turb_diff_mod::l_subfilter_vert && (blending_option == off || !turb_diff_mod::l_blend_isotropic)) return false;
  // kmkh, excf_nl_9c, ex_flux_tq, kmkhz_9c (its bl_res_inv refusal is reached only by columns with a resolved inversion)
  if (Keep_Ri_FA != except_disc_inv || kprof_cu == off || kprof_cu == klcl_entr) return false;
  if (flux_grad != Locketal2000 || !l_new_kcloudtop) return false;
  if (bl_res_inv != off && bl_res_inv != cosine_inv_flux) return false;
  // conv_diag_6a, conv_diag_comp_6a (its iconv_deep refusal is reached only by some cumulus columns), parcel_ascent
  if (!cv::l_jules_flux || cv::cnv_cold_pools > 0 || cv::icvdiag != 1 || cv::cvdiag_inv != 0 || cv::limit_pert_opt != 2 ||
      cv::iwtcs_diag2 != 0 || cv::cldbase_opt_sh == 1 || cv::iconv_deep == 2 || cv::plume_water_load != 0)
    return false;
  if (cv::iconv_congestus != 0 && cv::iconv_congestus != cv::imdi) return false;
  if (ci::forced_cu != ci::cbl_and_cu && ci::forced_cu != ci::forced_cu_cca && ci::forced_cu != ci::forced_cu_off) return false;
  // the device's copy of eta_theta_levels has a fixed size (bl_device_gen.hpp)
  return level_heights_mod::eta_theta_levels.size() <= 512;
}

// Runs the columns on the device; false when this call needs the host code (the options and diagnostics the device copy
// does not do, for which the host code throws).
bool run_device(kcap::Record& r, const int nlayers, const int seg_len) {
  using bl_exp_dev::BlExpDevice;
  if (!device_options_ok()) return false;
  for (const char* d : {"zht_data", "oblen_data", "cape_undilute_data"})
    if (r.get(d).count() > 1) return false;
  if (seg_len < 1) return true;
  BlExpDevice f;
  f.nlayers = nlayers;
  int slot = 0;
  const auto in = [&](const char* name) { return devphys::mirror(r, name, slot++); };
  const auto m_theta_in_wth = in("theta_data");
  const auto m_rho_in_w3 = in("rho_data");
  const auto m_rho_in_wth = in("rho_in_wth_data");
  const auto m_wetrho_in_wth = in("wetrho_in_wth_data");
  const auto m_exner_in_w3 = in("exner_data");
  const auto m_exner_in_wth = in("exner_in_wth_data");
  const auto m_u_in_w3 = in("u_in_w3_data");
  const auto m_v_in_w3 = in("v_in_w3_data");
  const auto m_w_in_wth = in("w_in_wth_data");
  const auto m_velocity_w2v = in("velocity_w2v_data");
  const auto m_m_v_n = in("mr_n_data");
  const auto m_m_cl_n = in("mr_n_1_data");
  const auto m_m_ci_n = in("mr_ice_data");
  const auto m_height_w3 = in("height_w3_data");
  const auto m_height_wth = in("height_wth_data");
  const auto m_dz_wth = in("dz_wth_data");
  const auto m_rdz_w3 = in("rdz_w3_data");
  const auto m_dtrdz_wth = in("dtrdz_wth_data");
  const auto m_shear = in("shear_data");
  const auto m_delta = in("delta_data");
  const auto m_max_diff_smag = in("max_diff_smag_data");
  const auto m_zh_2d = in("zh_data");
  const auto m_ntml_2d = in("ntml_data");
  const auto m_cumulus_2d = in("cumulus_data");
  const auto m_tile_fraction = in("tile_fraction_data");
  const auto m_sd_orog_2d = in("sd_orog_data");
  const auto m_peak_to_trough_orog = in("peak_to_trough_orog_data");
  const auto m_silhouette_area_orog = in("silhouette_area_orog_data");
  const auto m_tile_temperature = in("tile_temperature_data");
  const auto m_rhostar_2d = in("rhostar_data");
  const auto m_recip_l_mo_sea_2d = in("recip_l_mo_sea_data");
  const auto m_t1_sd_2d = in("t1_sd_2d_data");
  const auto m_q1_sd_2d = in("q1_sd_2d_data");
  const auto m_dtl_mphys = in("dtl_mphys_data");
  const auto m_dmt_mphys = in("dmt_mphys_data");
  const auto m_sw_heating_rate = in("sw_heating_rate_data");
  const auto m_lw_heating_rate = in("lw_heating_rate_data");
  const auto m_cf_bulk = in("cf_bulk_data");
  const auto m_cf_liquid = in("cf_liquid_data");
  const auto m_rh_crit = in("rh_crit_data");
  const auto m_tnuc = in("tnuc_data");
  const auto m_tnuc_nlcl = in("tnuc_nlcl_data");
  const auto m_dsldzm = in("dsldzm_data");
  const auto m_mix_len_bm = in("mix_len_bm_data");
  const auto m_wvar = in("wvar_data");
  const auto m_visc_m_blend = in("visc_m_data");
  const auto m_visc_h_blend = in("visc_h_data");
  const auto m_dw_bl = in("dw_bl_data");
  const auto m_rhokm_bl = in("rhokm_bl_data");
  const auto m_surf_interp = in("surf_interp_data");
  const auto m_rhokh_bl = in("rhokh_bl_data");
  const auto m_tke_bl = in("tke_bl_data");
  const auto m_ngstress_bl = in("ngstress_bl_data");
  const auto m_bq_bl = in("bq_bl_data");
  const auto m_bt_bl = in("bt_bl_data");
  const auto m_moist_flux_bl = in("moist_flux_bl_data");
  const auto m_heat_flux_bl = in("heat_flux_bl_data");
  const auto m_dtrdz_tq_bl = in("dtrdz_tq_bl_data");
  const auto m_fd_taux = in("fd_taux_data");
  const auto m_fd_tauy = in("fd_tauy_data");
  const auto m_sea_u_current = in("sea_u_current_ptr_data");
  const auto m_sea_v_current = in("sea_v_current_ptr_data");
  const auto m_lmix_bl = in("lmix_bl_data");
  const auto m_gradrinr = in("gradrinr_data");
  const auto m_z0m_eff = in("z0m_eff_data");
  const auto m_ustar = in("ustar_data");
  const auto m_zh_nonloc = in("zh_nonloc_data");
  const auto m_zhsc_2d = in("zhsc_data");
  const auto m_z_lcl = in("z_lcl_data");
  const auto m_inv_depth = in("inv_depth_data");
  const auto m_qcl_at_inv_top = in("qcl_at_inv_top_data");
  const auto m_shallow_flag = in("shallow_flag_data");
  const auto m_uw0_flux = in("uw0_flux_data");
  const auto m_vw0_flux = in("vw0_flux_data");
  const auto m_lcl_height = in("lcl_height_data");
  const auto m_parcel_top = in("parcel_top_data");
  const auto m_level_parcel_top = in("level_parcel_top_data");
  const auto m_wstar_2d = in("wstar_data");
  const auto m_thv_flux = in("thv_flux_data");
  const auto m_parcel_buoyancy = in("parcel_buoyancy_data");
  const auto m_qsat_at_lcl = in("qsat_at_lcl_data");
  const auto m_bl_weight_1dbl = in("bl_weight_1dbl_data");
  const auto m_bl_type_ind = in("bl_type_ind_data");
  const auto m_level_ent = in("level_ent_data");
  const auto m_level_ent_dsc = in("level_ent_dsc_data");
  const auto m_ent_we_lim = in("ent_we_lim_data");
  const auto m_ent_t_frac = in("ent_t_frac_data");
  const auto m_ent_zrzi = in("ent_zrzi_data");
  const auto m_ent_we_lim_dsc = in("ent_we_lim_dsc_data");
  const auto m_ent_t_frac_dsc = in("ent_t_frac_dsc_data");
  const auto m_ent_zrzi_dsc = in("ent_zrzi_dsc_data");
  const auto m_map_wth = in("map_wtheta");
  const auto m_map_w3 = in("map_w3");
  const auto m_map_2d = in("map_ads1_zh");
  const auto m_map_tile = in("map_ads2_tile_fraction");
  const auto m_map_surf = in("map_ads3_surf_interp");
  const auto m_map_bl = in("map_ads4_bl_type_ind");
  const auto m_map_ent = in("map_ads5_ent_we_lim");
  f.theta_in_wth = m_theta_in_wth.ptr<double>();
  f.rho_in_w3 = m_rho_in_w3.ptr<double>();
  f.rho_in_wth = m_rho_in_wth.ptr<double>();
  f.wetrho_in_wth = m_wetrho_in_wth.ptr<double>();
  f.exner_in_w3 = m_exner_in_w3.ptr<double>();
  f.exner_in_wth = m_exner_in_wth.ptr<double>();
  f.u_in_w3 = m_u_in_w3.ptr<double>();
  f.v_in_w3 = m_v_in_w3.ptr<double>();
  f.w_in_wth = m_w_in_wth.ptr<double>();
  f.velocity_w2v = m_velocity_w2v.ptr<double>();
  f.m_v_n = m_m_v_n.ptr<double>();
  f.m_cl_n = m_m_cl_n.ptr<double>();
  f.m_ci_n = m_m_ci_n.ptr<double>();
  f.height_w3 = m_height_w3.ptr<double>();
  f.height_wth = m_height_wth.ptr<double>();
  f.dz_wth = m_dz_wth.ptr<double>();
  f.rdz_w3 = m_rdz_w3.ptr<double>();
  f.dtrdz_wth = m_dtrdz_wth.ptr<double>();
  f.shear = m_shear.ptr<double>();
  f.delta = m_delta.ptr<double>();
  f.max_diff_smag = m_max_diff_smag.ptr<double>();
  f.zh_2d = m_zh_2d.ptr<double>();
  f.ntml_2d = m_ntml_2d.ptr<int32_t>();
  f.cumulus_2d = m_cumulus_2d.ptr<int32_t>();
  f.tile_fraction = m_tile_fraction.ptr<double>();
  f.sd_orog_2d = m_sd_orog_2d.ptr<double>();
  f.peak_to_trough_orog = m_peak_to_trough_orog.ptr<double>();
  f.silhouette_area_orog = m_silhouette_area_orog.ptr<double>();
  f.tile_temperature = m_tile_temperature.ptr<double>();
  f.rhostar_2d = m_rhostar_2d.ptr<double>();
  f.recip_l_mo_sea_2d = m_recip_l_mo_sea_2d.ptr<double>();
  f.t1_sd_2d = m_t1_sd_2d.ptr<double>();
  f.q1_sd_2d = m_q1_sd_2d.ptr<double>();
  f.dtl_mphys = m_dtl_mphys.ptr<double>();
  f.dmt_mphys = m_dmt_mphys.ptr<double>();
  f.sw_heating_rate = m_sw_heating_rate.ptr<double>();
  f.lw_heating_rate = m_lw_heating_rate.ptr<double>();
  f.cf_bulk = m_cf_bulk.ptr<double>();
  f.cf_liquid = m_cf_liquid.ptr<double>();
  f.rh_crit = m_rh_crit.ptr<double>();
  f.tnuc = m_tnuc.ptr<double>();
  f.tnuc_nlcl = m_tnuc_nlcl.ptr<double>();
  f.dsldzm = m_dsldzm.ptr<double>();
  f.mix_len_bm = m_mix_len_bm.ptr<double>();
  f.wvar = m_wvar.ptr<double>();
  f.visc_m_blend = m_visc_m_blend.ptr<double>();
  f.visc_h_blend = m_visc_h_blend.ptr<double>();
  f.dw_bl = m_dw_bl.ptr<double>();
  f.rhokm_bl = m_rhokm_bl.ptr<double>();
  f.surf_interp = m_surf_interp.ptr<double>();
  f.rhokh_bl = m_rhokh_bl.ptr<double>();
  f.tke_bl = m_tke_bl.ptr<double>();
  f.ngstress_bl = m_ngstress_bl.ptr<double>();
  f.bq_bl = m_bq_bl.ptr<double>();
  f.bt_bl = m_bt_bl.ptr<double>();
  f.moist_flux_bl = m_moist_flux_bl.ptr<double>();
  f.heat_flux_bl = m_heat_flux_bl.ptr<double>();
  f.dtrdz_tq_bl = m_dtrdz_tq_bl.ptr<double>();
  f.fd_taux = m_fd_taux.ptr<double>();
  f.fd_tauy = m_fd_tauy.ptr<double>();
  f.sea_u_current = m_sea_u_current.ptr<double>();
  f.sea_v_current = m_sea_v_current.ptr<double>();
  f.lmix_bl = m_lmix_bl.ptr<double>();
  f.gradrinr = m_gradrinr.ptr<double>();
  f.z0m_eff = m_z0m_eff.ptr<double>();
  f.ustar = m_ustar.ptr<double>();
  f.zh_nonloc = m_zh_nonloc.ptr<double>();
  f.zhsc_2d = m_zhsc_2d.ptr<double>();
  f.z_lcl = m_z_lcl.ptr<double>();
  f.inv_depth = m_inv_depth.ptr<double>();
  f.qcl_at_inv_top = m_qcl_at_inv_top.ptr<double>();
  f.shallow_flag = m_shallow_flag.ptr<int32_t>();
  f.uw0_flux = m_uw0_flux.ptr<double>();
  f.vw0_flux = m_vw0_flux.ptr<double>();
  f.lcl_height = m_lcl_height.ptr<double>();
  f.parcel_top = m_parcel_top.ptr<double>();
  f.level_parcel_top = m_level_parcel_top.ptr<int32_t>();
  f.wstar_2d = m_wstar_2d.ptr<double>();
  f.thv_flux = m_thv_flux.ptr<double>();
  f.parcel_buoyancy = m_parcel_buoyancy.ptr<double>();
  f.qsat_at_lcl = m_qsat_at_lcl.ptr<double>();
  f.bl_weight_1dbl = m_bl_weight_1dbl.ptr<double>();
  f.bl_type_ind = m_bl_type_ind.ptr<int32_t>();
  f.level_ent = m_level_ent.ptr<int32_t>();
  f.level_ent_dsc = m_level_ent_dsc.ptr<int32_t>();
  f.ent_we_lim = m_ent_we_lim.ptr<double>();
  f.ent_t_frac = m_ent_t_frac.ptr<double>();
  f.ent_zrzi = m_ent_zrzi.ptr<double>();
  f.ent_we_lim_dsc = m_ent_we_lim_dsc.ptr<double>();
  f.ent_t_frac_dsc = m_ent_t_frac_dsc.ptr<double>();
  f.ent_zrzi_dsc = m_ent_zrzi_dsc.ptr<double>();
  f.ndf_wth = r.i4s("ndf_wtheta");
  f.undf_wth = r.i4s("undf_wtheta");
  f.map_wth = m_map_wth.ptr<int32_t>();
  f.ndf_w3 = r.i4s("ndf_w3");
  f.undf_w3 = r.i4s("undf_w3");
  f.map_w3 = m_map_w3.ptr<int32_t>();
  f.ndf_2d = r.i4s("ndf_ads1_zh");
  f.undf_2d = r.i4s("undf_ads1_zh");
  f.map_2d = m_map_2d.ptr<int32_t>();
  f.ndf_tile = r.i4s("ndf_ads2_tile_fraction");
  f.undf_tile = r.i4s("undf_ads2_tile_fraction");
  f.map_tile = m_map_tile.ptr<int32_t>();
  f.ndf_surf = r.i4s("ndf_ads3_surf_interp");
  f.undf_surf = r.i4s("undf_ads3_surf_interp");
  f.map_surf = m_map_surf.ptr<int32_t>();
  f.ndf_bl = r.i4s("ndf_ads4_bl_type_ind");
  f.undf_bl = r.i4s("undf_ads4_bl_type_ind");
  f.map_bl = m_map_bl.ptr<int32_t>();
  f.ndf_ent = r.i4s("ndf_ads5_ent_we_lim");
  f.undf_ent = r.i4s("undf_ads5_ent_we_lim");
  f.map_ent = m_map_ent.ptr<int32_t>();
  const auto t_launch = std::chrono::steady_clock::now();
  cudaStream_t stream = Kokkos::DefaultExecutionSpace().cuda_stream();
  bdev::upload(stream);
  // The columns run in chunks so that the per-thread arenas stay a modest managed buffer.
  const std::size_t slice = bl_exp_arena_bytes(nlayers);
  const int chunk = int(std::max<std::size_t>(64, std::min<std::size_t>(4096, (std::size_t(192) << 20) / slice)));
  void* arena = devphys::scratch(slot, std::size_t(std::min(chunk, seg_len)) * slice);
  for (int first = 0; first < seg_len; first += chunk) {
    f.first = first;
    devarena::column_launch(f, std::min(chunk, seg_len - first), arena, slice);
  }
  devphys::wait();
  if (std::getenv("LFRIC_BDEV_PEAK")) {  // the highest arena use of any column (to size bl_exp_arena_bytes)
    std::size_t peak = 0;
    for (int c = 0; c < std::min(chunk, seg_len); ++c)
      peak = std::max(peak, reinterpret_cast<const std::size_t*>(static_cast<const char*>(arena) + std::size_t(c) * slice)[2]);
    std::fprintf(stderr, "bl_exp device: arena peak %zu of %zu bytes, %d columns, launch+kernel %.3f s\n", peak, slice, seg_len,
                 std::chrono::duration<double>(std::chrono::steady_clock::now() - t_launch).count());
  }
  for (const auto* m : {
  &m_zh_2d, &m_ntml_2d, &m_cumulus_2d, &m_rh_crit, &m_tnuc_nlcl, &m_dsldzm,
  &m_mix_len_bm, &m_wvar, &m_visc_m_blend, &m_visc_h_blend, &m_dw_bl, &m_rhokm_bl,
  &m_surf_interp, &m_rhokh_bl, &m_tke_bl, &m_ngstress_bl, &m_bq_bl, &m_bt_bl,
  &m_moist_flux_bl, &m_heat_flux_bl, &m_dtrdz_tq_bl, &m_fd_taux, &m_fd_tauy, &m_lmix_bl,
  &m_gradrinr, &m_zh_nonloc, &m_zhsc_2d, &m_z_lcl, &m_inv_depth, &m_qcl_at_inv_top,
  &m_shallow_flag, &m_uw0_flux, &m_vw0_flux, &m_lcl_height, &m_parcel_top, &m_level_parcel_top,
  &m_wstar_2d, &m_thv_flux, &m_parcel_buoyancy, &m_qsat_at_lcl, &m_bl_weight_1dbl, &m_bl_type_ind,
  &m_level_ent, &m_level_ent_dsc, &m_ent_we_lim, &m_ent_t_frac, &m_ent_zrzi, &m_ent_we_lim_dsc,
  &m_ent_t_frac_dsc, &m_ent_zrzi_dsc})
    m->out();
  for (const auto* m : {
  &m_theta_in_wth, &m_rho_in_w3, &m_rho_in_wth, &m_wetrho_in_wth, &m_exner_in_w3, &m_exner_in_wth,
  &m_u_in_w3, &m_v_in_w3, &m_w_in_wth, &m_velocity_w2v, &m_m_v_n, &m_m_cl_n,
  &m_m_ci_n, &m_height_w3, &m_height_wth, &m_dz_wth, &m_rdz_w3, &m_dtrdz_wth,
  &m_shear, &m_delta, &m_max_diff_smag, &m_tile_fraction, &m_sd_orog_2d, &m_peak_to_trough_orog,
  &m_silhouette_area_orog, &m_tile_temperature, &m_rhostar_2d, &m_recip_l_mo_sea_2d, &m_t1_sd_2d, &m_q1_sd_2d,
  &m_dtl_mphys, &m_dmt_mphys, &m_sw_heating_rate, &m_lw_heating_rate, &m_cf_bulk, &m_cf_liquid,
  &m_tnuc, &m_sea_u_current, &m_sea_v_current, &m_z0m_eff, &m_ustar, &m_map_wth,
  &m_map_w3, &m_map_2d, &m_map_tile, &m_map_surf, &m_map_bl, &m_map_ent})
    m->done();
  return true;
}

}  // namespace
#endif  // KOKKOS_ENABLE_CUDA

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  const NamelistFile& nml = ctx.config;
  planet_constants_mod::init(nml);
  jules_surface_mod::init_fm_drag(nml);
  extrusion_config_mod::init_planet_radius(nml);
  nlsizes_namelist_mod::init_bl_levels(nml);
  nlsizes_namelist_mod::init_model_levels(nml);
  mixing_config_mod::init(nml);
  bl_option_mod::init(nml);
  cv_run_mod::init(nml);
  cloud_inputs_mod::init_precip_cloud(nml);
  cloud_inputs_mod::init_pc2_initiation(nml);
  cloud_inputs_mod::init_bl_cloud(nml);
  mphys_inputs_mod::l_subgrid_qcl_mp = nml.get_logical("microphysics", "turb_gen_mixph", false);
  mphys_inputs_mod::l_progn_tnuc = nml.get_logical("microphysics", "prog_tnuc", false);
  timestep_mod::init(nml);
  level_heights_mod::init(nml);
  const int nlayers = r.i4s("nlayers_theta"), seg_len = r.i4s("ncell_2d_no_halos");
  tuning_segments_mod::init_bl_segment_size(nml, seg_len);

  // um_domain_init: nl_bl_levels from the eta levels
  {
    const double domain_height = nml.get_real("extrusion", "domain_height");
    int k = 1;
    while (k < nlsizes_namelist_mod::bl_levels && domain_height * level_heights_mod::eta_theta_levels[k] < 6000.0) ++k;
    bl_option_mod::nl_bl_levels = k;
  }
  // um_domain_init: delta_lambda = (sum of delta over the owned Wtheta dofs) / (their number * planet_radius),
  // summed over all ranks. A driver that has the other ranks' delta fields presets cderived_mod::delta_lambda
  // (kcap_tests does, from the captured bl_exp calls of every rank); then it is left alone.
  if (cderived_mod::delta_lambda == -1073741824.0) {
    kcap::Array& d = r.get("delta_data");
    const double* dd = d.r8();
    const std::size_t owned = std::min<std::size_t>(d.count(), std::size_t(seg_len) * std::size_t(nlayers + 1));
    double sum_delta = 0.0, sum_ones = 0.0;
    for (std::size_t i = 0; i < owned; ++i) {
      sum_delta += dd[i];
      sum_ones += 1.0;
    }
    cderived_mod::delta_lambda = sum_delta / (sum_ones * extrusion_config_mod::planet_radius);
    cderived_mod::delta_phi = cderived_mod::delta_lambda;
  }
  (void)nlayers;

#ifdef KOKKOS_ENABLE_CUDA
  if (devphys::enabled() && run_device(r, nlayers, seg_len)) return;
#endif

  auto R = [&](const char* nm) { return r.r8(nm); };
  auto I = [&](const char* nm) { return r.i4(nm); };
  auto opt = [&](const char* nm) -> double* { return r.get(nm).count() > 1 ? r.r8(nm) : nullptr; };
  // The columns are independent and the call tree writes no shared state, so the chunks of columns run in
  // parallel (support/column_chunks.hpp); the Fortran threads the column loops inside instead.
  for_column_chunks("bl_exp_chunks", seg_len, [&](const int first, const int n) {
    bl_exp_code(nlayers,
                 n,
                 R("theta_data"),
                 R("rho_data"),
                 R("rho_in_wth_data"),
                 R("wetrho_in_wth_data"),
                 R("exner_data"),
                 R("exner_in_wth_data"),
                 R("u_in_w3_data"),
                 R("v_in_w3_data"),
                 R("w_in_wth_data"),
                 R("velocity_w2v_data"),
                 R("mr_n_data"),
                 R("mr_n_1_data"),
                 R("mr_ice_data"),
                 R("height_w3_data"),
                 R("height_wth_data"),
                 R("dz_wth_data"),
                 R("rdz_w3_data"),
                 R("dtrdz_wth_data"),
                 R("shear_data"),
                 R("delta_data"),
                 R("max_diff_smag_data"),
                 R("zh_data"),
                 I("ntml_data"),
                 I("cumulus_data"),
                 R("tile_fraction_data"),
                 R("sd_orog_data"),
                 R("peak_to_trough_orog_data"),
                 R("silhouette_area_orog_data"),
                 R("tile_temperature_data"),
                 R("rhostar_data"),
                 R("recip_l_mo_sea_data"),
                 R("t1_sd_2d_data"),
                 R("q1_sd_2d_data"),
                 R("dtl_mphys_data"),
                 R("dmt_mphys_data"),
                 R("sw_heating_rate_data"),
                 R("lw_heating_rate_data"),
                 R("cf_bulk_data"),
                 R("cf_liquid_data"),
                 R("rh_crit_data"),
                 R("tnuc_data"),
                 R("tnuc_nlcl_data"),
                 R("dsldzm_data"),
                 R("mix_len_bm_data"),
                 R("wvar_data"),
                 R("visc_m_data"),
                 R("visc_h_data"),
                 R("dw_bl_data"),
                 R("rhokm_bl_data"),
                 R("surf_interp_data"),
                 R("rhokh_bl_data"),
                 R("tke_bl_data"),
                 R("ngstress_bl_data"),
                 R("bq_bl_data"),
                 R("bt_bl_data"),
                 R("moist_flux_bl_data"),
                 R("heat_flux_bl_data"),
                 R("dtrdz_tq_bl_data"),
                 R("fd_taux_data"),
                 R("fd_tauy_data"),
                 R("sea_u_current_ptr_data"),
                 R("sea_v_current_ptr_data"),
                 R("lmix_bl_data"),
                 R("gradrinr_data"),
                 R("z0m_eff_data"),
                 R("ustar_data"),
                 R("zh_nonloc_data"),
                 R("zhsc_data"),
                 R("z_lcl_data"),
                 R("inv_depth_data"),
                 R("qcl_at_inv_top_data"),
                 I("shallow_flag_data"),
                 R("uw0_flux_data"),
                 R("vw0_flux_data"),
                 R("lcl_height_data"),
                 R("parcel_top_data"),
                 I("level_parcel_top_data"),
                 R("wstar_data"),
                 R("thv_flux_data"),
                 R("parcel_buoyancy_data"),
                 R("qsat_at_lcl_data"),
                 R("bl_weight_1dbl_data"),
                 I("bl_type_ind_data"),
                 I("level_ent_data"),
                 I("level_ent_dsc_data"),
                 R("ent_we_lim_data"),
                 R("ent_t_frac_data"),
                 R("ent_zrzi_data"),
                 R("ent_we_lim_dsc_data"),
                 R("ent_t_frac_dsc_data"),
                 R("ent_zrzi_dsc_data"),
                 opt("zht_data"),
                 opt("oblen_data"),
                 opt("cape_undilute_data"),
                 r.i4s("ndf_wtheta"),
                 r.i4s("undf_wtheta"),
                 I("map_wtheta") + first * r.i4s("ndf_wtheta"),
                 r.i4s("ndf_w3"),
                 r.i4s("undf_w3"),
                 I("map_w3") + first * r.i4s("ndf_w3"),
                 r.i4s("ndf_ads1_zh"),
                 r.i4s("undf_ads1_zh"),
                 I("map_ads1_zh") + first * r.i4s("ndf_ads1_zh"),
                 r.i4s("ndf_ads2_tile_fraction"),
                 r.i4s("undf_ads2_tile_fraction"),
                 I("map_ads2_tile_fraction") + first * r.i4s("ndf_ads2_tile_fraction"),
                 r.i4s("ndf_ads3_surf_interp"),
                 r.i4s("undf_ads3_surf_interp"),
                 I("map_ads3_surf_interp") + first * r.i4s("ndf_ads3_surf_interp"),
                 r.i4s("ndf_ads4_bl_type_ind"),
                 r.i4s("undf_ads4_bl_type_ind"),
                 I("map_ads4_bl_type_ind") + first * r.i4s("ndf_ads4_bl_type_ind"),
                 r.i4s("ndf_ads5_ent_we_lim"),
                 r.i4s("undf_ads5_ent_we_lim"),
                 I("map_ads5_ent_we_lim") + first * r.i4s("ndf_ads5_ent_we_lim"));
  });
}

}  // namespace

LFRIC_KCAP_KERNEL("bl_exp", run);
LFRIC_KCAP_DEVICE_KERNEL("bl_exp");

}  // namespace lfric::physics
