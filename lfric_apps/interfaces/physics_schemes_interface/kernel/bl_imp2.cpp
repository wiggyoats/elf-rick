// bl_imp2_kernel_mod (lfric_atm), ported bit for bit for the UM boundary layer
// with the PC2 cloud scheme (the Smith and bimodal cloud schemes, Leonard
// terms, water tracers and CASIM throw).
#include "interfaces/physics_schemes_interface/kernel/bl_imp2.hpp"

#include <cmath>
#include <stdexcept>

#include "support/column_chunks.hpp"
#include "support/device_mirror_cache.hpp"
#include "support/fortran.hpp"
#include "science/physics_schemes/hoc/gen/ls_arcld.hpp"
#include "support/kcap.hpp"
#include "science/physics_schemes/um/modules/atm_fields_bounds_mod.hpp"
#include "science/physics_schemes/um/bdy_impl4.hpp"
#include "science/physics_schemes/um/bm_ctl.hpp"
#include "science/physics_schemes/um/bl_lsp.hpp"
#include "support/farray.hpp"
#include "science/physics_schemes/um/modules/bl_option_mod.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/cv_run_mod.hpp"
#include "science/physics_schemes/um/modules/extrusion_config_mod.hpp"
#include "science/physics_schemes/um/modules/free_tracers_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/gen_phys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"
#include "science/physics_schemes/um/modules/pc2_constants_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/timestep_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"
#include "science/physics_schemes/um/pc2_bl_forced_cu.hpp"
#include "science/physics_schemes/um/pc2_bl_inhom_ice.hpp"
#include "science/physics_schemes/um/pc2_delta_hom_turb.hpp"
#ifdef KOKKOS_ENABLE_CUDA
#include "science/physics_schemes/um/bl_imp2_device_gen.hpp"
#endif

namespace lfric::physics {

namespace {

enum LowestLevel { lowest_level_constant, lowest_level_flux, lowest_level_gradient };

// Configuration values the kernel reads from namelists (set by the runner).
struct Config {
  bool cloud_um = false, scheme_pc2 = false, fric_heating = false, leonard_term = false;
  int outer_iterations = 0;
  LowestLevel lowest_level = lowest_level_gradient;
} cfg;

}  // namespace

void bl_imp2_code(int32_t nlayers, int32_t seg_len, int32_t outer, int32_t loop, const double* wetrho_in_wth,
                  const double* exner_in_w3, const double* exner_in_wth, const double* theta_latest,
                  const double* height_w3, const double* height_wth, const int32_t* ntml_2d,
                  const int32_t* cumulus_2d, double* dtheta_bl, const double* diss_u, const double* diss_v,
                  double* m_v, double* m_cl, const double* m_ci, double* m_s, double* cf_area, double* cf_ice,
                  double* cf_liq, double* cf_bulk, double* cca, double* ccw, const double* rh_crit_wth,
                  const double* dsldzm, const double* mix_len_bm, const double* wvar,
                  const double* gradrinr, const double* tau_dec_bm, const double* tau_hom_bm,
                  const double* tau_mph_bm, double* rhokh_bl, const double* bq_bl, const double* bt_bl,
                  double* moist_flux_bl, double* heat_flux_bl, const double* dtrdz_tq_bl, const double* rdz_tq_bl,
                  const double* thetal_inc_leonard_wth, const double* mt_inc_leonard_wth, double* z_lcl,
                  const double* inv_depth, const double* qcl_at_inv_top, const double* zh_nonloc,
                  const double* zh_2d, const double* zhsc_2d, const int32_t* bl_type_ind, double* dqw_wth,
                  double* dtl_wth, const double* dqw_nt_wth, const double* dtl_nt_wth, double* qw_wth,
                  double* tl_wth, const double* ct_ctq_wth, double* fqw_star_w3, double* ftl_star_w3,
                  int32_t ndf_wth, int32_t, const int32_t* map_wth, int32_t ndf_w3, int32_t, const int32_t* map_w3,
                  int32_t ndf_2d, int32_t, const int32_t* map_2d, int32_t ndf_bl, int32_t,
                  const int32_t* map_bl) {
  using namespace bl_option_mod;
  using planet_constants_mod::cp;  // cp_bl
  using planet_constants_mod::g;   // g_bl
  using planet_constants_mod::kappa;
  using planet_constants_mod::lcrcp;
  using planet_constants_mod::p_zero;
  const int bl_levels = nlsizes_namelist_mod::bl_levels;
  const double planet_radius = extrusion_config_mod::planet_radius;
  const double lc = water_constants_mod::lc;
  const double timestep = timestep_mod::timestep;
  const double sqrt2 = std::sqrt(2.0);
  const int n = seg_len;

  // Fortran f(i) is f[i - 1]; map(1,i) is map[(i-1)*ndf].
  auto wth = [&](int i) { return map_wth[(i - 1) * ndf_wth]; };
  auto w3 = [&](int i) { return map_w3[(i - 1) * ndf_w3]; };
  auto d2 = [&](int i) { return map_2d[(i - 1) * ndf_2d]; };
  auto bl = [&](int i) { return map_bl[(i - 1) * ndf_bl]; };

  // Locals (uninitialised until set: signalling NaN / 31173)
  A2<double> t_latest(1, n, 1, nlayers), q_latest(1, n, 1, nlayers), qcl_latest(1, n, 1, nlayers),
      qcf_latest(1, n, 1, nlayers), qcf2_latest(1, n, 1, nlayers), area_cloud_fraction(1, n, 1, nlayers),
      cf_latest(1, n, 1, nlayers), cfl_latest(1, n, 1, nlayers), cff_latest(1, n, 1, nlayers),
      t_earliest(1, n, 1, nlayers), q_earliest(1, n, 1, nlayers), qcl_earliest(1, n, 1, nlayers),
      qcf_earliest(1, n, 1, nlayers), cf_earliest(1, n, 1, nlayers), cfl_earliest(1, n, 1, nlayers),
      cff_earliest(1, n, 1, nlayers), qt_force(1, n, 1, nlayers), tl_force(1, n, 1, nlayers),
      t_inc_pc2(1, n, 1, nlayers), q_inc_pc2(1, n, 1, nlayers), qcl_inc_pc2(1, n, 1, nlayers),
      bcf_inc_pc2(1, n, 1, nlayers), cfl_inc_pc2(1, n, 1, nlayers), z_theta(1, n, 1, nlayers),
      z_rho(1, n, 1, nlayers), cca0(1, n, 1, nlayers), ccw0(1, n, 1, nlayers);
  A2<double> r_rho_levels(1, n, 1, nlayers), rho_wet_tq(1, n, 1, nlayers);
  A2<double> fqw(1, n, 1, bl_levels), ftl(1, n, 1, bl_levels), rhokh(1, n, 1, bl_levels),
      bq_gb(1, n, 1, bl_levels), bt_gb(1, n, 1, bl_levels), dtrdz_charney_grid(1, n, 1, bl_levels),
      rdz_charney_grid(1, n, 1, bl_levels), qw(1, n, 1, bl_levels), tl(1, n, 1, bl_levels),
      dqw(1, n, 1, bl_levels), dtl(1, n, 1, bl_levels), fqw_star(1, n, 1, bl_levels),
      ftl_star(1, n, 1, bl_levels), ct_ctq(1, n, 1, bl_levels), dqw_nt(1, n, 1, bl_levels),
      dtl_nt(1, n, 1, bl_levels), dissip_u(1, n, 1, bl_levels), dissip_v(1, n, 1, bl_levels);
  A2<double> p_theta_levels(1, n, 0, nlayers);
  A1<double> zh(1, n), bl_type_3(1, n), bl_type_4(1, n), bl_type_6(1, n), zhnl(1, n), zlcl_mix(1, n), zlcl(1, n),
      dzh(1, n), qcl_inv_top(1, n);
  A1<double> gamma1(1, n), gamma2(1, n), fric_heating_blyr(1, n), fric_heating_incv(1, n);
  A1<int> ntml(1, n), nblyr(1, n), ccb0(1, n), cct0(1, n), lcbase0(1, n);
  A1<int> cumulus(1, n, 0);  // logical
  A1<double> i1(1, n), e1(1, n), e2(1, n);
  double weight1, weight2, weight3, ftl_m, fqw_m, f_buoy_m, dissip_mol, fric_heating_inc, z_blyr;
  bool l_correct;
  (void)ccb0; (void)cct0; (void)lcbase0;

  // Initialisation of variables and arrays
  for (int i = 1; i <= n; ++i)
    for (int k = 1; k <= nlayers; ++k) r_rho_levels(i, k) = height_w3[w3(i) + k - 1 - 1] + planet_radius;
  if (loop == 1) {
    for (int i = 1; i <= n; ++i)
      for (int k = 1; k <= bl_levels; ++k) {
        dqw_nt(i, k) = dqw_nt_wth[wth(i) + k - 1];
        dtl_nt(i, k) = dtl_nt_wth[wth(i) + k - 1];
        dtrdz_charney_grid(i, k) = dtrdz_tq_bl[wth(i) + k - 1];
      }
  } else {
    for (int i = 1; i <= n; ++i)
      for (int k = 2; k <= bl_levels; ++k) {
        fqw_star(i, k) = fqw_star_w3[w3(i) + k - 1 - 1];
        ftl_star(i, k) = ftl_star_w3[w3(i) + k - 1 - 1];
      }
  }

  // Things passed from other parametrization schemes on this timestep
  for (int i = 1; i <= n; ++i)
    for (int k = 1; k <= bl_levels; ++k) {
      rhokh(i, k) = rhokh_bl[w3(i) + k - 1 - 1];
      fqw(i, k) = moist_flux_bl[w3(i) + k - 1 - 1];
      ftl(i, k) = heat_flux_bl[w3(i) + k - 1 - 1];
      dqw(i, k) = dqw_wth[wth(i) + k - 1];
      dtl(i, k) = dtl_wth[wth(i) + k - 1];
      qw(i, k) = qw_wth[wth(i) + k - 1];
      tl(i, k) = tl_wth[wth(i) + k - 1];
      ct_ctq(i, k) = ct_ctq_wth[wth(i) + k - 1];
      rdz_charney_grid(i, k) = rdz_tq_bl[w3(i) + k - 1 - 1];
    }

  // Increments / fields with increments added
  if (loop == 2 && cfg.scheme_pc2) {
    for (int i = 1; i <= n; ++i)
      for (int k = 1; k <= nlayers; ++k) {
        t_earliest(i, k) = theta_latest[wth(i) + k - 1] * exner_in_wth[wth(i) + k - 1];
        q_earliest(i, k) = m_v[wth(i) + k - 1];
      }
  }

  // Code from ni_imp_ctl
  const bool l_ftl = true, l_fqw = true;  // bl_diag%l_ftl, l_fqw

  for (int i = 1; i <= n; ++i) {
    const double p1 = bl_type_ind[bl(i) + 0 - 1] * pstb + (1.0 - bl_type_ind[bl(i) + 0 - 1]) * puns;
    const double p2 = bl_type_ind[bl(i) + 1 - 1] * pstb + (1.0 - bl_type_ind[bl(i) + 1 - 1]) * puns;
    const double pnonl = fmax2(p1, p2);
    i1(i) = (1.0 + 1.0 / sqrt2) * (1.0 + pnonl);
    e1(i) = (1.0 + 1.0 / sqrt2) * (pnonl + (1.0 / sqrt2) + std::sqrt(pnonl * (sqrt2 - 1.0) + 0.5));
    e2(i) = (1.0 + 1.0 / sqrt2) * (pnonl + (1.0 / sqrt2) - std::sqrt(pnonl * (sqrt2 - 1.0) + 0.5));
    gamma1(i) = i1(i);
  }

  if (loop == 1) {
    for (int i = 1; i <= n; ++i) gamma2(i) = i1(i) - e1(i);
    l_correct = false;
  } else {
    for (int i = 1; i <= n; ++i) gamma2(i) = i1(i) - e2(i);
    l_correct = true;
  }

  bdy_impl4(n, bl_levels, l_correct, gamma1, gamma2, rdz_charney_grid, r_rho_levels, dtrdz_charney_grid, ct_ctq,
            dqw_nt, dtl_nt, qw, tl, fqw, ftl, fqw_star, ftl_star, dqw, dtl, rhokh, l_ftl, l_fqw, t_latest, q_latest);

  if (loop == 2) {
    for (int i = 1; i <= n; ++i) zh(i) = zh_2d[d2(i) - 1];
    for (int k = 1; k <= nlayers; ++k)
      for (int i = 1; i <= n; ++i) {
        z_theta(i, k) = height_wth[wth(i) + k - 1] - height_wth[wth(i) - 1];
        z_rho(i, k) = height_w3[w3(i) + k - 1 - 1] - height_wth[wth(i) - 1];
      }

    if (cfg.fric_heating) {
      for (int i = 1; i <= n; ++i)
        for (int k = 1; k <= bl_levels; ++k) {
          rho_wet_tq(i, k) = wetrho_in_wth[wth(i) + k - 1];
          bq_gb(i, k) = bq_bl[wth(i) + k - 1 - 1];
          bt_gb(i, k) = bt_bl[wth(i) + k - 1 - 1];
          dissip_u(i, k) = diss_u[w3(i) + k - 1 - 1];
          dissip_v(i, k) = diss_v[w3(i) + k - 1 - 1];
        }

      for (int i = 1; i <= n; ++i) {
        nblyr(i) = 1;
        int k = 1;

        weight1 = z_rho(i, k + 1);
        weight2 = z_theta(i, k);
        weight3 = z_rho(i, k + 1) - z_theta(i, k);
        ftl_m = weight2 * ftl(i, k + 1) + weight3 * ftl(i, k);
        fqw_m = weight2 * fqw(i, k + 1) + weight3 * fqw(i, k);
        f_buoy_m = g * (bt_gb(i, k) * (ftl_m / cp) + bq_gb(i, k) * fqw_m) / weight1;

        dissip_mol = dissip_u(i, k) + dissip_v(i, k) + f_buoy_m;
        fric_heating_inc = fmax2(0.0, timestep * dissip_mol / (cp * rho_wet_tq(i, k)));

        fric_heating_blyr(i) = fric_heating_inc * z_rho(i, 2);
      }

      for (int k = 2; k <= bl_levels - 1; ++k) {
        for (int i = 1; i <= n; ++i) {
          weight1 = z_rho(i, k + 1) - z_rho(i, k);
          weight2 = z_theta(i, k) - z_rho(i, k);
          weight3 = z_rho(i, k + 1) - z_theta(i, k);
          ftl_m = weight2 * ftl(i, k + 1) + weight3 * ftl(i, k);
          fqw_m = weight2 * fqw(i, k + 1) + weight3 * fqw(i, k);

          f_buoy_m = g * (bt_gb(i, k) * (ftl_m / cp) + bq_gb(i, k) * fqw_m) / weight1;

          dissip_mol = dissip_u(i, k) + dissip_v(i, k) + f_buoy_m;
          fric_heating_incv(i) = fmax2(0.0, timestep * dissip_mol / (cp * rho_wet_tq(i, k)));

          if (z_theta(i, k) <= zh(i)) {
            nblyr(i) = k;
            fric_heating_blyr(i) = fric_heating_blyr(i) + fric_heating_incv(i) * (z_rho(i, k + 1) - z_rho(i, k));
          } else {
            t_latest(i, k) = t_latest(i, k) + fric_heating_incv(i);
            // bl_diag%l_dtfric is false (no STASH request): dtfric diagnostic not stored
          }
        }
      }

      for (int i = 1; i <= n; ++i) {
        z_blyr = z_rho(i, nblyr(i) + 1);
        fric_heating_blyr(i) = fric_heating_blyr(i) / z_blyr;

        for (int k = 1; k <= nblyr(i); ++k) {
          fric_heating_inc = 2.0 * fric_heating_blyr(i) * (1.0 - z_theta(i, k) / z_blyr);
          t_latest(i, k) = t_latest(i, k) + fric_heating_inc;
        }
      }
    }  // fric_heating

    // Cloud section from ni_imp_ctl
    for (int i = 1; i <= n; ++i)
      for (int k = bl_levels + 1; k <= nlayers; ++k) {
        t_latest(i, k) = theta_latest[wth(i) + k - 1] * exner_in_wth[wth(i) + k - 1] - (lc * m_cl[wth(i) + k - 1]) / cp;
        q_latest(i, k) = m_v[wth(i) + k - 1] + m_cl[wth(i) + k - 1];
      }

    if (cfg.cloud_um) {
      for (int i = 1; i <= n; ++i) {
        cumulus(i) = (cumulus_2d[d2(i) - 1] == 1);
        ntml(i) = ntml_2d[d2(i) - 1];
        dzh(i) = inv_depth[d2(i) - 1];
        for (int k = 0; k <= nlayers; ++k) p_theta_levels(i, k) = p_zero * frpow(exner_in_wth[wth(i) + k - 1], 1.0 / kappa);
        for (int k = 1; k <= nlayers; ++k) {
          qcl_latest(i, k) = m_cl[wth(i) + k - 1];
          qcf_latest(i, k) = m_s[wth(i) + k - 1];
          qcf2_latest(i, k) = m_ci[wth(i) + k - 1];
        }
      }
      if (cfg.scheme_pc2) {
        for (int k = 1; k <= nlayers; ++k)
          for (int i = 1; i <= n; ++i) {
            qcl_earliest(i, k) = qcl_latest(i, k);
            qcf_earliest(i, k) = qcf_latest(i, k);
          }
      }

      for (int i = 1; i <= n; ++i)
        for (int k = 1; k <= nlayers; ++k) {
          cfl_latest(i, k) = cf_liq[wth(i) + k - 1];
          cff_latest(i, k) = cf_ice[wth(i) + k - 1];
          cf_latest(i, k) = cf_bulk[wth(i) + k - 1];
        }

      // Remove qcf from T(liquid) and Q(vapour+liquid)
      if (!l_noice_in_turb) bl_lsp(n, bl_levels, qcf_latest, q_latest, t_latest);

      if (cloud_inputs_mod::i_cld_vn == cloud_inputs_mod::i_cld_pc2) {
        for (int i = 1; i <= n; ++i) {
          zhnl(i) = zh_nonloc[d2(i) - 1];
          zlcl(i) = z_lcl[d2(i) - 1];
          qcl_inv_top(i) = qcl_at_inv_top[d2(i) - 1];
          bl_type_3(i) = bl_type_ind[bl(i) + 2 - 1];
          bl_type_4(i) = bl_type_ind[bl(i) + 3 - 1];
          bl_type_6(i) = bl_type_ind[bl(i) + 5 - 1];
          zlcl_mix(i) = 0.0;
        }
        for (int k = 1; k <= nlayers; ++k)
          for (int i = 1; i <= n; ++i) {
            cf_earliest(i, k) = cf_latest(i, k);
            cfl_earliest(i, k) = cfl_latest(i, k);
            cff_earliest(i, k) = cff_latest(i, k);
          }

        // Inhomogeneous forcing of ice
        if (!mphys_inputs_mod::l_casim)
          pc2_bl_inhom_ice(n, nlayers, qcf_latest, qcf_earliest, cff_earliest, cff_latest, cf_latest);

        // Homogeneous forcing of the liquid cloud
        for (int k = 1; k <= nlayers; ++k)
          for (int i = 1; i <= n; ++i) {
            qt_force(i, k) = (q_latest(i, k) - (q_earliest(i, k) + qcl_earliest(i, k)));
            tl_force(i, k) = (t_latest(i, k) - (t_earliest(i, k) - lc * qcl_earliest(i, k) / cp));
          }

        if (cfg.leonard_term) throw std::runtime_error("bl_imp2: leonard_term not ported");
        (void)thetal_inc_leonard_wth; (void)mt_inc_leonard_wth;

        V2<double> p_th{&p_theta_levels(1, 1), 1, n, 1};
        pc2_delta_hom_turb(n, nlayers, p_th, t_earliest, q_earliest, qcl_earliest, cf_latest, cfl_latest,
                           cff_latest, tl_force, qt_force, t_inc_pc2, q_inc_pc2, qcl_inc_pc2, bcf_inc_pc2,
                           cfl_inc_pc2, 0.0, 0.0, gen_phys_inputs_mod::l_mr_physics);

        if (cloud_inputs_mod::i_pc2_init_logic < pc2_constants_mod::pc2init_logic_smooth) {
          for (int k = 1; k <= nlayers; ++k)
            for (int i = 1; i <= n; ++i) {
              if ((cumulus(i) && k <= ntml(i)) ||
                  (cloud_inputs_mod::forced_cu >= on && (bl_type_3(i) > 0.5 || bl_type_4(i) > 0.5) &&
                   z_theta(i, k) < zlcl(i))) {
                t_inc_pc2(i, k) = (-lcrcp) * qcl_earliest(i, k);
                q_inc_pc2(i, k) = qcl_earliest(i, k);
                qcl_inc_pc2(i, k) = (-qcl_earliest(i, k));
                cfl_inc_pc2(i, k) = (-cfl_earliest(i, k));
                bcf_inc_pc2(i, k) = cff_latest(i, k) - cf_earliest(i, k);
              }
            }
        }

        if (!cv_run_mod::l_param_conv) {
          for (int i = 1; i <= n; ++i)
            if (cumulus(i)) zlcl_mix(i) = zlcl(i);
        }

        if (cloud_inputs_mod::forced_cu >= on) {
          for (int i = 1; i <= n; ++i)
            if (bl_type_3(i) > 0.5 || bl_type_4(i) > 0.5) zlcl_mix(i) = zlcl(i);
        }

        for (int k = 1; k <= nlayers; ++k)
          for (int i = 1; i <= n; ++i) {
            t_latest(i, k) = t_earliest(i, k) + tl_force(i, k) + t_inc_pc2(i, k);
            q_latest(i, k) = q_earliest(i, k) + qt_force(i, k) + q_inc_pc2(i, k);
            qcl_latest(i, k) = qcl_earliest(i, k) + qcl_inc_pc2(i, k);
            cfl_latest(i, k) = cfl_earliest(i, k) + cfl_inc_pc2(i, k);
            cf_latest(i, k) = cf_earliest(i, k) + bcf_inc_pc2(i, k);
          }

        // Parametrize "forced cumulus clouds" at top of well-mixed BL
        if (cloud_inputs_mod::forced_cu >= on) {
          for (int i = 1; i <= n; ++i)
            for (int k = 1; k <= nlayers; ++k) {
              cca0(i, k) = cca[wth(i) + k - 1];
              ccw0(i, k) = ccw[wth(i) + k - 1];
            }
          pc2_bl_forced_cu(n, nlayers, zhnl, dzh, zlcl, bl_type_3, bl_type_6, z_theta, qcl_inv_top, cca0, ccw0,
                           ccb0, cct0, lcbase0, cfl_latest, cf_latest, qcl_latest, q_latest, t_latest,
                           free_tracers_inputs_mod::l_wtrac);
          for (int k = 1; k <= nlayers; ++k)
            for (int i = 1; i <= n; ++i) {
              cca[wth(i) + k - 1] = cca0(i, k);
              ccw[wth(i) + k - 1] = ccw0(i, k);
            }
        }

        // Copy updated cloud fractions to the in/out variables
        for (int k = 1; k <= nlayers; ++k)
          for (int i = 1; i <= n; ++i)
            area_cloud_fraction(i, k) = fmax2(fmin2(cf_latest(i, k), 1.0), 0.0);

        // update BL prognostics
        if (outer == cfg.outer_iterations)
          for (int i = 1; i <= n; ++i) z_lcl[d2(i) - 1] = zlcl_mix(i);
      } else if (cloud_inputs_mod::i_cld_vn == cloud_inputs_mod::i_cld_smith) {
        // Smith cloud scheme (Section BL.4b): Tl and qT to T, q and qcl, and the cloud fractions (ls_arcld,
        // translated in physics/hoc). The run passes the whole domain (n = ncells: um_sizes_init(ncells)).
        A2<double> rhcpt(1, n, 1, nlayers), p_rho_levels(1, n, 1, nlayers), p_rho_minus_one(1, n, 0, nlayers),
            qcf_total(1, n, 1, nlayers);
        A1<double> xx_cos_theta_latitude(1, n);  // (never set in the Fortran; ls_arcld does not read it here)
        for (int i = 1; i <= n; ++i)
          for (int k = 1; k <= nlayers; ++k) {
            rhcpt(i, k) = rh_crit_wth[wth(i) + k - 1];
            p_rho_levels(i, k) = p_zero * frpow(exner_in_w3[w3(i) + k - 1 - 1], 1.0 / kappa);
          }
        for (int i = 1; i <= n; ++i) p_rho_minus_one(i, 0) = p_theta_levels(i, 0);
        for (int k = 1; k <= nlayers - 1; ++k)
          for (int i = 1; i <= n; ++i) p_rho_minus_one(i, k) = p_rho_levels(i, k + 1);
        for (int i = 1; i <= n; ++i) p_rho_minus_one(i, nlayers) = 0.0;
        constexpr int levels_per_level = 3;
        const int large_levels = (nlayers - 2) * levels_per_level + 2;
        for (int k = 1; k <= nlayers; ++k)
          for (int i = 1; i <= n; ++i)
            qcf_total(i, k) = mphys_inputs_mod::l_mcr_qcf2 ? qcf_latest(i, k) + qcf2_latest(i, k) : qcf_latest(i, k);
        std::vector<lg> cumulus_l(std::size_t(n), 0);
        for (int i = 1; i <= n; ++i) cumulus_l[std::size_t(i - 1)] = cumulus(i) != 0;
        int error_code = 0;
        atm_fields_bounds_mod::set_bounds_all(n, 1, nlayers);
        hoc::ls_arcld(&p_theta_levels(1, 0), rhcpt.v.data(), &p_rho_minus_one(1, 0), n, 1, bl_levels,
                      levels_per_level, large_levels, xx_cos_theta_latitude.v.data(), ntml.v.data(), cumulus_l.data(),
                      gen_phys_inputs_mod::l_mr_physics, qcf_total.v.data(), t_latest.v.data(), q_latest.v.data(),
                      qcl_latest.v.data(), area_cloud_fraction.v.data(), cf_latest.v.data(), cfl_latest.v.data(),
                      cff_latest.v.data(), error_code);
        atm_fields_bounds_mod::set_bounds_all(1, 1, nlayers);
      } else {
        // Bimodal cloud scheme (Section BL.4v)
        A1<double> zhsc(1, n), bl_type_7(1, n);
        A2<double> tau_dec_in(1, n, 1, nlayers), tau_hom_in(1, n, 1, nlayers), tau_mph_in(1, n, 1, nlayers),
            wvar_in(1, n, 1, nlayers), mix_len_in(1, n, 1, nlayers), tgrad_in(1, n, 1, nlayers),
            ri_bm(1, n, 1, nlayers), qcf_total(1, n, 1, nlayers), sskew(1, n, 1, nlayers),
            svar_turb(1, n, 1, nlayers), svar_bm(1, n, 1, nlayers), entzone(1, n, 1, nlayers);
        for (int i = 1; i <= n; ++i) {
          zhsc(i) = zhsc_2d[d2(i) - 1];
          bl_type_7(i) = bl_type_ind[bl(i) + 6 - 1];
          for (int k = 1; k <= nlayers; ++k) {
            tau_dec_in(i, k) = tau_dec_bm[wth(i) + k - 1];
            tau_hom_in(i, k) = tau_hom_bm[wth(i) + k - 1];
            tau_mph_in(i, k) = tau_mph_bm[wth(i) + k - 1];
            wvar_in(i, k) = wvar[wth(i) + k - 1];
          }
        }
        if (cloud_inputs_mod::i_bm_ez_opt == cloud_inputs_mod::i_bm_ez_entpar) {
          // Length-scale used for entraining parcel mode construction method
          for (int i = 1; i <= n; ++i)
            for (int k = 1; k <= nlayers; ++k) mix_len_in(i, k) = mix_len_bm[wth(i) + k - 1];
        } else {
          // SL-gradient used for stable-layer mode construction method
          for (int i = 1; i <= n; ++i)
            for (int k = 1; k <= nlayers; ++k) tgrad_in(i, k) = dsldzm[wth(i) + k - 1];
        }

        // Store Richardson number and components for zh_eff
        for (int i = 1; i <= n; ++i) {
          for (int k = 1; k <= bl_levels - 1; ++k) ri_bm(i, k) = gradrinr[wth(i) + k - 1];
          for (int k = bl_levels; k <= nlayers; ++k) ri_bm(i, k) = 10.0;
        }

        if (mphys_inputs_mod::l_casim && mphys_inputs_mod::l_mcr_qcf2) {
          // Two ice prognostics in use. Sum them together
          for (int k = 1; k <= nlayers; ++k)
            for (int i = 1; i <= n; ++i) qcf_total(i, k) = qcf_latest(i, k) + qcf2_latest(i, k);
        } else {
          for (int k = 1; k <= nlayers; ++k)
            for (int i = 1; i <= n; ++i) qcf_total(i, k) = qcf_latest(i, k);
        }

        bm_ctl(n, &p_theta_levels(1, 1), tgrad_in.v.data(), wvar_in.v.data(), tau_dec_in.v.data(),
               tau_hom_in.v.data(), tau_mph_in.v.data(), z_theta.v.data(), ri_bm.v.data(), mix_len_in.v.data(),
               zh.v.data(), zhsc.v.data(), dzh.v.data(), bl_type_7.v.data(), nlayers,
               gen_phys_inputs_mod::l_mr_physics, t_latest.v.data(), cf_latest.v.data(), q_latest.v.data(),
               qcf_total.v.data(), qcl_latest.v.data(), cfl_latest.v.data(), cff_latest.v.data(), sskew.v.data(),
               svar_turb.v.data(), svar_bm.v.data(), entzone.v.data(), false);

        for (int k = 1; k <= nlayers; ++k)
          for (int i = 1; i <= n; ++i) area_cloud_fraction(i, k) = cf_latest(i, k);
      }

      // update cloud fractions only if using cloud scheme
      for (int k = 1; k <= nlayers; ++k)
        for (int i = 1; i <= n; ++i) {
          cf_bulk[wth(i) + k - 1] = cf_latest(i, k);
          cf_ice[wth(i) + k - 1] = cff_latest(i, k);
          cf_liq[wth(i) + k - 1] = cfl_latest(i, k);
          cf_area[wth(i) + k - 1] = area_cloud_fraction(i, k);
        }
      for (int i = 1; i <= n; ++i) {
        cf_ice[wth(i) + 0 - 1] = cf_ice[wth(i) + 1 - 1];
        cf_liq[wth(i) + 0 - 1] = cf_liq[wth(i) + 1 - 1];
        cf_bulk[wth(i) + 0 - 1] = cf_bulk[wth(i) + 1 - 1];
        cf_area[wth(i) + 0 - 1] = cf_area[wth(i) + 1 - 1];
      }
    }  // cloud_um

    // Update main model prognostics
    for (int i = 1; i <= n; ++i)
      for (int k = 1; k <= nlayers; ++k) {
        dtheta_bl[wth(i) + k - 1] = t_latest(i, k) / exner_in_wth[wth(i) + k - 1] - theta_latest[wth(i) + k - 1];
        m_v[wth(i) + k - 1] = q_latest(i, k);
      }
    if (cfg.cloud_um) {
      for (int k = 1; k <= nlayers; ++k)
        for (int i = 1; i <= n; ++i) m_cl[wth(i) + k - 1] = qcl_latest(i, k);
      for (int i = 1; i <= n; ++i) m_cl[wth(i) - 1] = m_cl[wth(i) + 1 - 1];
      if (!mphys_inputs_mod::l_casim) {
        for (int k = 1; k <= nlayers; ++k)
          for (int i = 1; i <= n; ++i) m_s[wth(i) + k - 1] = qcf_latest(i, k);
        for (int i = 1; i <= n; ++i) m_s[wth(i) - 1] = m_s[wth(i) + 1 - 1];
      }
    }

    // Update lowest-level values
    switch (cfg.lowest_level) {
      case lowest_level_constant:
        for (int i = 1; i <= n; ++i) {
          dtheta_bl[wth(i) - 1] = t_latest(i, 1) / exner_in_wth[wth(i) + 1 - 1] - theta_latest[wth(i) - 1];
          m_v[wth(i) - 1] = m_v[wth(i) + 1 - 1];
        }
        break;
      case lowest_level_gradient:
        for (int i = 1; i <= n; ++i) {
          dtheta_bl[wth(i) - 1] = t_latest(i, 1) / exner_in_wth[wth(i) + 1 - 1] -
                                  z_theta(i, 1) *
                                      (t_latest(i, 2) / exner_in_wth[wth(i) + 2 - 1] -
                                       t_latest(i, 1) / exner_in_wth[wth(i) + 1 - 1]) /
                                      (z_theta(i, 2) - z_theta(i, 1)) -
                                  theta_latest[wth(i) - 1];
          m_v[wth(i) - 1] = m_v[wth(i) + 1 - 1] -
                            z_theta(i, 1) * (m_v[wth(i) + 2 - 1] - m_v[wth(i) + 1 - 1]) / (z_theta(i, 2) - z_theta(i, 1));
        }
        break;
      case lowest_level_flux:
        for (int i = 1; i <= n; ++i) {
          dtheta_bl[wth(i) - 1] = t_latest(i, 1) / exner_in_wth[wth(i) + 1 - 1] + ftl(i, 1) / (cp * rhokh(i, 1)) -
                                  theta_latest[wth(i) - 1];
          m_v[wth(i) - 1] = m_v[wth(i) + 1 - 1] + fqw(i, 1) / rhokh(i, 1);
        }
        break;
    }
  } else {  // loop = 1
    for (int k = 1; k <= bl_levels - 1; ++k)
      for (int i = 1; i <= n; ++i) {
        fqw_star_w3[w3(i) + k - 1] = fqw_star(i, k + 1);
        ftl_star_w3[w3(i) + k - 1] = ftl_star(i, k + 1);
      }
  }

  for (int k = 0; k <= bl_levels - 1; ++k)
    for (int i = 1; i <= n; ++i) {
      heat_flux_bl[w3(i) + k - 1] = ftl(i, k + 1);
      moist_flux_bl[w3(i) + k - 1] = fqw(i, k + 1);
      rhokh_bl[w3(i) + k - 1] = rhokh(i, k + 1);
    }
  for (int k = 1; k <= bl_levels; ++k)
    for (int i = 1; i <= n; ++i) {
      dqw_wth[wth(i) + k - 1] = dqw(i, k);
      dtl_wth[wth(i) + k - 1] = dtl(i, k);
      qw_wth[wth(i) + k - 1] = qw(i, k);
      tl_wth[wth(i) + k - 1] = tl(i, k);
    }
}

namespace {

// Whether the configuration is one the device copy of bl_imp2 may run; device_options_ok (below) then tests the module
// variables the kernel reads, which run() has set.
bool device_config_ok(const NamelistFile& c) {
  if (c.get_string("blayer", "bl_scheme", "Kprof") == "HoC") return false;  // (no case of it has been compared)
  return !c.get_logical("mixing", "leonard_term", false);
}

}  // namespace

bool bl_imp2_runs_on_device([[maybe_unused]] const NamelistFile& c) {
  return devphys::bl2_enabled() && device_config_ok(c);
}

#ifdef KOKKOS_ENABLE_CUDA
namespace {

// Every refusal of the host call tree is a trap in the device copy, so each has its condition here and the host code, which
// refuses by name, gets those calls. A new refusal in one of the files of the bl_imp2 target of tools/gen_bl_device.py needs
// its condition here.
bool device_options_ok() {
  namespace ci = cloud_inputs_mod;
  if (cfg.leonard_term) return false;
  if (!cfg.cloud_um) return true;
  if (ci::i_cld_vn == ci::i_cld_pc2) return !free_tracers_inputs_mod::l_wtrac;  // pc2_bl_forced_cu
  if (ci::i_cld_vn == ci::i_cld_smith)  // ls_arcld, ls_cld
    return ci::i_cld_area == pc2_constants_mod::acf_cusack && ci::ice_fraction_method == ci::min_liq_overlap;
  if (ci::i_cld_vn == ci::i_cld_bimodal)  // bm_ctl
    return gen_phys_inputs_mod::l_mr_physics && ci::ice_fraction_method != ci::cloud_top_temp;
  return false;
}

// Bytes of arena per column: about 50 work arrays of nlayers doubles in bl_imp2_code, and in the cloud scheme about 40 more
// (bimodal) or the equal of 65 (Smith, on three sublevels per level), with 32 bytes of headers each.
std::size_t arena_bytes(const int nlayers) { return std::size_t(1600) * nlayers + 32768; }

// Runs the columns on the device; false when this call needs the host code.
bool run_device(kcap::Record& r, const NamelistFile& c, const int seg_len) {
  if (!device_config_ok(c) || !device_options_ok()) return false;
  if (seg_len < 1) return true;
  devphys::MirrorSet m(r, true);
  bdev_imp2::BlImp2Columns f;
  f.nlayers = r.i4s("nlayers_wetrho_in_wth");
  f.outer = r.i4s("outer");
  f.loop = r.i4s("loop");
  f.wetrho_in_wth = m("wetrho_in_wth_data");
  f.exner_in_wth = m("exner_in_wth_data");
  f.theta_latest = m("theta_latest_data");
  f.height_w3 = m("height_w3_data");
  f.height_wth = m("height_wth_data");
  f.ntml_2d = m("ntml_data");
  f.cumulus_2d = m("cumulus_data");
  f.dtheta_bl = m("dtheta_bl_data");
  f.diss_u = m("diss_u_data");
  f.diss_v = m("diss_v_data");
  f.m_v = m("mr_data");
  f.m_cl = m("mr_1_data");
  f.m_ci = m("mr_2_data");
  f.m_s = m("mr_3_data");
  f.cf_area = m("cf_area_data");
  f.cf_ice = m("cf_fro_data");
  f.cf_liq = m("cf_liq_data");
  f.cf_bulk = m("cf_bulk_data");
  f.cca = m("cca_data");
  f.ccw = m("ccw_data");
  f.rhokh_bl = m("rhokh_data");
  f.bq_bl = m("bq_bl_data");
  f.bt_bl = m("bt_bl_data");
  f.moist_flux_bl = m("fqw_data");
  f.heat_flux_bl = m("ftl_data");
  f.dtrdz_tq_bl = m("dtrdz_tq_bl_data");
  f.rdz_tq_bl = m("rdz_w3_data");
  f.z_lcl = m("z_lcl_data");
  f.inv_depth = m("inv_depth_data");
  f.qcl_at_inv_top = m("qcl_at_inv_top_data");
  f.zh_nonloc = m("zh_nonloc_data");
  f.zh_2d = m("zh_data");
  f.bl_type_ind = m("bl_type_ind_data");
  f.dqw_wth = m("dqw_data");
  f.dtl_wth = m("dtl_data");
  f.dqw_nt_wth = m("dqw_nt_data");
  f.dtl_nt_wth = m("dtl_nt_data");
  f.qw_wth = m("qw_data");
  f.tl_wth = m("tl_data");
  f.ct_ctq_wth = m("ct_ctq_data");
  f.fqw_star_w3 = m("fqw_star_data");
  f.ftl_star_w3 = m("ftl_star_data");
  f.ndf_wth = r.i4s("ndf_wtheta");
  f.map_wth = m("map_wtheta");
  f.ndf_w3 = r.i4s("ndf_w3");
  f.map_w3 = m("map_w3");
  f.ndf_2d = r.i4s("ndf_ads1_ntml");
  f.map_2d = m("map_ads1_ntml");
  f.ndf_bl = r.i4s("ndf_ads2_bl_type_ind");
  f.map_bl = m("map_ads2_bl_type_ind");
  // Inputs that only one cloud scheme reads are sent only with it; the others' members stay null, as do the two Leonard
  // increments (thetal_inc_leonard_wth, mt_inc_leonard_wth).
  if (cfg.cloud_um && cloud_inputs_mod::i_cld_vn == cloud_inputs_mod::i_cld_smith) {
    f.exner_in_w3 = m("exner_data");
    f.rh_crit_wth = m("rh_crit_data");
    // ls_arcld and ls_cld size and index their arrays with the module's bounds. The host gives them the whole domain
    // (n columns in one row); here each thread has one column, so the bounds are those of one column in one row, which the
    // host code itself sets again after the call. They do nothing in these routines but loop over the columns: no
    // column reads another's values, and the only test on the number of columns (multrhc: one critical relative humidity
    // for all, or one a column) takes rhcrit(1,1,k), which is the column's own value here.
    atm_fields_bounds_mod::set_bounds_all(1, 1, f.nlayers);
  } else if (cfg.cloud_um && cloud_inputs_mod::i_cld_vn == cloud_inputs_mod::i_cld_bimodal) {
    f.dsldzm = m("dsldzm_data");
    f.mix_len_bm = m("mix_len_bm_data");
    f.wvar = m("wvar_data");
    f.gradrinr = m("gradrinr_data");
    f.tau_dec_bm = m("tau_dec_bm_data");
    f.tau_hom_bm = m("tau_hom_bm_data");
    f.tau_mph_bm = m("tau_mph_bm_data");
    f.zhsc_2d = m("zhsc_data");
  }
  bdev_imp2::Params prm;
  prm.cloud_um = cfg.cloud_um;
  prm.scheme_pc2 = cfg.scheme_pc2;
  prm.fric_heating = cfg.fric_heating;
  prm.leonard_term = cfg.leonard_term;
  prm.outer_iterations = cfg.outer_iterations;
  static_assert(int(bdev_imp2::lowest_level_constant) == int(lowest_level_constant) &&
                int(bdev_imp2::lowest_level_flux) == int(lowest_level_flux) &&
                int(bdev_imp2::lowest_level_gradient) == int(lowest_level_gradient));
  prm.lowest_level = int(cfg.lowest_level);
  bdev_imp2::upload(Kokkos::DefaultExecutionSpace().cuda_stream(), true, prm);
  devphys::launch_columns(f, seg_len, arena_bytes(f.nlayers), true, 0, "bl_imp2");
  // After loop 1 the next reader of these is the bl_imp or bl_imp2 of loop 2 (jules_imp, on the host, reads rhokh, qw and tl).
  if (f.loop == 1)
    for (const char* n : {"dtheta_bl_data", "mr_data", "mr_1_data", "mr_3_data", "cf_area_data", "cf_fro_data", "cf_liq_data",
                          "cf_bulk_data", "cca_data", "ccw_data", "z_lcl_data", "fqw_data", "ftl_data", "dqw_data", "dtl_data",
                          "fqw_star_data", "ftl_star_data"})
      m.stay(n);
  m.finish();
  return true;
}

}  // namespace
#endif  // KOKKOS_ENABLE_CUDA

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  const auto& c = ctx.config;
  nlsizes_namelist_mod::init_bl_levels(c);
  bl_option_mod::init(c);
  planet_constants_mod::init(c);
  extrusion_config_mod::init_planet_radius(c);
  timestep_mod::init(c);
  gen_phys_inputs_mod::l_mr_physics = true;
  cloud_inputs_mod::init_precip_cloud(c);
  cloud_inputs_mod::init_bl_cloud(c);
  cloud_inputs_mod::init_cloud_area(c);
  cloud_inputs_mod::init_pc2_homog_g_method(c);
  cloud_inputs_mod::init_pc2_initiation(c);
  cv_run_mod::init(c);
  mphys_inputs_mod::init(c);
  cfg.cloud_um = cloud_inputs_mod::cloud_um(c);
  cfg.scheme_pc2 = cfg.cloud_um && c.get_string("cloud", "scheme") == "pc2";
  cfg.fric_heating = c.get_logical("blayer", "fric_heating");
  cfg.leonard_term = c.get_logical("mixing", "leonard_term", false);
  cfg.outer_iterations = c.get_int("timestepping", "outer_iterations");
  const std::string ll = c.get_string("physics", "lowest_level");
  if (ll == "constant") cfg.lowest_level = lowest_level_constant;
  else if (ll == "flux") cfg.lowest_level = lowest_level_flux;
  else if (ll == "gradient") cfg.lowest_level = lowest_level_gradient;
  else throw std::runtime_error("bl_imp2: unknown lowest_level " + ll);
  // CASIM: l_casim only skips pc2_bl_inhom_ice and the m_s update (done in bl_imp2_code)
  if (mphys_inputs_mod::l_casim) mphys_inputs_mod::l_mcr_qcf2 = true;  // um_physics_init_mod, microphysics_casim

#ifdef KOKKOS_ENABLE_CUDA
  if (devphys::bl2_enabled() && run_device(r, c, r.i4s("ncell_2d_no_halos"))) return;
#endif

  // The columns are independent and the call tree writes no shared state, so the chunks of columns run in
  // parallel (support/column_chunks.hpp); the Fortran threads the column loops inside instead.
  // (the Smith scheme's ls_arcld reads the module bounds (pdims, tdims): one chunk of every column)
  for_column_chunks("bl_imp2_chunks", r.i4s("ncell_2d_no_halos"), [&](const int first, const int n) {
    bl_imp2_code(r.i4s("nlayers_wetrho_in_wth"), n, r.i4s("outer"), r.i4s("loop"),
                 r.r8("wetrho_in_wth_data"), r.r8("exner_data"), r.r8("exner_in_wth_data"), r.r8("theta_latest_data"),
                 r.r8("height_w3_data"), r.r8("height_wth_data"), r.i4("ntml_data"), r.i4("cumulus_data"),
                 r.r8("dtheta_bl_data"), r.r8("diss_u_data"), r.r8("diss_v_data"), r.r8("mr_data"),
                 r.r8("mr_1_data"), r.r8("mr_2_data"), r.r8("mr_3_data"), r.r8("cf_area_data"), r.r8("cf_fro_data"),
                 r.r8("cf_liq_data"), r.r8("cf_bulk_data"), r.r8("cca_data"), r.r8("ccw_data"), r.r8("rh_crit_data"),
                 r.r8("dsldzm_data"), r.r8("mix_len_bm_data"), r.r8("wvar_data"), r.r8("gradrinr_data"),
                 r.r8("tau_dec_bm_data"), r.r8("tau_hom_bm_data"), r.r8("tau_mph_bm_data"), r.r8("rhokh_data"),
                 r.r8("bq_bl_data"), r.r8("bt_bl_data"), r.r8("fqw_data"), r.r8("ftl_data"),
                 r.r8("dtrdz_tq_bl_data"), r.r8("rdz_w3_data"), r.r8("thetal_inc_leonard_data"),
                 r.r8("mt_inc_leonard_data"), r.r8("z_lcl_data"), r.r8("inv_depth_data"),
                 r.r8("qcl_at_inv_top_data"), r.r8("zh_nonloc_data"), r.r8("zh_data"), r.r8("zhsc_data"),
                 r.i4("bl_type_ind_data"), r.r8("dqw_data"), r.r8("dtl_data"), r.r8("dqw_nt_data"),
                 r.r8("dtl_nt_data"), r.r8("qw_data"), r.r8("tl_data"), r.r8("ct_ctq_data"), r.r8("fqw_star_data"),
                 r.r8("ftl_star_data"), r.i4s("ndf_wtheta"), r.i4s("undf_wtheta"), r.i4("map_wtheta") + first * r.i4s("ndf_wtheta"),
                 r.i4s("ndf_w3"), r.i4s("undf_w3"), r.i4("map_w3") + first * r.i4s("ndf_w3"), r.i4s("ndf_ads1_ntml"),
                 r.i4s("undf_ads1_ntml"), r.i4("map_ads1_ntml") + first * r.i4s("ndf_ads1_ntml"), r.i4s("ndf_ads2_bl_type_ind"),
                 r.i4s("undf_ads2_bl_type_ind"), r.i4("map_ads2_bl_type_ind") + first * r.i4s("ndf_ads2_bl_type_ind"));
  }, cloud_inputs_mod::i_cld_vn == cloud_inputs_mod::i_cld_smith ? 0 : column_chunk_size);
}

}  // namespace

LFRIC_KCAP_KERNEL("bl_imp2", run);
static const devphys::Bl2DeviceRegistrar bl_imp2_device_registrar("bl_imp2");  // LFRIC_BL2_DEVICE=1

}  // namespace lfric::physics
