// mphys_turb_gen_mixed_phase (UM large_scale_precipitation/mphys_turb_gen_mixed_phase.f90).
#include "support/scratch_alloc.hpp"
#include "science/physics_schemes/um/mphys_turb_gen_mixed_phase.hpp"

#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <vector>

#include "support/fortran.hpp"
#include "science/physics_schemes/um/lsp_moments.hpp"
#include "science/physics_schemes/um/modules/conversions_mod.hpp"
#include "science/physics_schemes/um/modules/free_tracers_inputs_mod.hpp"
#include "jules/host/stochastic_physics_run_mod.hpp"
#include "science/physics_schemes/um/modules/gen_phys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/lsp_dif_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_constants_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_ice_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "casim/mphys_parameters.hpp"
#include "science/physics_schemes/um/modules/thresholds.hpp"

namespace lfric::physics {

// mphys_turb_gen_mixed_phase
void mphys_turb_gen_mixed_phase(double* q_work, double* t_work, double* qcl_work, double* qcf_work, double* q_inc,
                                double* qcl_inc, double* cfl_inc, double* cf_inc, double* t_inc, double* dqcl_mp,
                                int bl_levels, const double* bl_w_var, double* cff_work, double* cfl_work,
                                double* cf_work, const double* q_n, const double* cfl_n, const double* cf_n,
                                const double* p_layer_centres, const double* rhodz_dry, const double* rhodz_moist,
                                const double* deltaz, double* qcl_mpt, double* tau_d, double* inv_prt,
                                double* disprate, double* inv_mt, double* si_avg, double* dcfl_mp,
                                double* sigma2_s, int model_levels, int row_length, const double* qcf2_work,
                                const double* icenumber, const double* snownumber) {
  using namespace mphys_inputs_mod;
  using namespace mphys_constants_mod;
  using namespace planet_constants_mod;
  using namespace lsp_dif_mod;
  // (the Fortran sets the module's mp_czero to the perturbed value with RP2b; it is the same at every use)
  namespace rp = stochastic_physics_run_mod;
  const double mp_czero =
      rp::l_rp2 && rp::i_rp_scheme == rp::i_rp2b ? rp::mp_czero_rp[rp::rp_idx - 1] : mphys_inputs_mod::mp_czero;
  using conversions_mod::pi;
  using conversions_mod::zerodegc;
  using water_constants_mod::lc;
  using water_constants_mod::lf;

  // tdims: row_length = rl (the kernel's seg_len: the Fortran sees the columns in tdims), rows = 1.
  // (i,1,k) with k from 1 -> (i-1) + rl*(k-1); with k from 0 -> (i-1) + rl*k.
  const int rl = row_length;
  auto i1 = [&](int i, int k) { return std::size_t(i - 1) + std::size_t(rl) * (k - 1); };
  auto i0 = [&](int i, int k) { return std::size_t(i - 1) + std::size_t(rl) * k; };
  const int k_end = model_levels;
  const int nbins_mp = 100;
  const bool l_subgrid_cfl_mp_by_erosion = false;

  if (l_casim && (!qcf2_work || !icenumber || !snownumber))
    throw std::runtime_error("mphys_turb_gen_mixed_phase: l_casim needs qcf2_work, icenumber and snownumber");
  if (!gen_phys_inputs_mod::l_mr_physics) throw std::runtime_error("mphys_turb_gen_mixed_phase: l_mr_physics=.false. not ported");
  if (free_tracers_inputs_mod::l_wtrac) throw std::runtime_error("mphys_turb_gen_mixed_phase: l_wtrac not ported");
  // l_rp2 .and. i_rp_scheme == i_rp2b (stochastic physics random parameters) is off in this configuration.
  (void)rhodz_moist;

  svec<double> t_local2d(rl), q_local2d(rl), qsi_2d(rl), qsw_2d(rl), mom1(rl), rho_air(rl), rho_dry(rl);
  svec<double> cff_inv(std::size_t(rl) * k_end);

  // CASIM's ice and snow size distributions (the UM's lsp_moments otherwise)
  double ipcx = 0.0, ipdx = 0.0, spcx = 0.0, spdx = 0.0;
  double gam_1_imu_id = 0.0, gam_1_imu = 0.0, gam_1_smu_sd = 0.0, gam_1_smu = 0.0;
  if (l_casim) {
    namespace mp = casim::mphys_parameters;
    ipcx = mp::ice_params.c_x;
    ipdx = mp::ice_params.d_x;
    const double imu = mp::ice_params.fix_mu;
    spcx = mp::snow_params.c_x;
    spdx = mp::snow_params.d_x;
    const double smu = mp::snow_params.fix_mu;
    gam_1_imu_id = std::tgamma(1 + imu + ipdx);
    gam_1_imu = std::tgamma(1 + imu);
    gam_1_smu_sd = std::tgamma(1 + smu + spdx);
    gam_1_smu = std::tgamma(1 + smu);
  }

  double t_limit = zerodegc - 0.01;
  double siw_lim = mp_smallnum;

  for (int k = 1; k <= k_end; ++k)
    for (int i = 1; i <= rl; ++i) {
      const std::size_t x = i1(i, k);
      dqcl_mp[x] = 0.0;
      qcl_mpt[x] = 0.0;
      tau_d[x] = -2.0;  // To isolate points where the scheme is not used.
      inv_prt[x] = 0.0;
      disprate[x] = 0.0;
      inv_mt[x] = 0.0;
      si_avg[x] = 0.0;
      dcfl_mp[x] = 0.0;
      sigma2_s[x] = 0.0;
    }

  for (int k = 1; k <= bl_levels - 1; ++k) {
    for (int i = 1; i <= rl; ++i) {
      q_local2d[i - 1] = q_work[i1(i, k)];
      t_local2d[i - 1] = t_work[i1(i, k)];
      rho_dry[i - 1] = rhodz_dry[i1(i, k)] / deltaz[i1(i, k)];
      rho_air[i - 1] = rho_dry[i - 1];
      cff_inv[i1(i, k)] = 1.0 / fmax2(cff_work[i1(i, k)], 0.001);
    }

    qsat_mix(qsi_2d.data(), t_local2d.data(), &p_layer_centres[i0(1, k)], rl);
    qsat_wat_mix(qsw_2d.data(), t_local2d.data(), &p_layer_centres[i0(1, k)], rl);

    if (l_casim) {
      // ice moment 1 from CASIM's ice and snow
      for (int i = 1; i <= rl; ++i) {
        const double ni = icenumber[i0(i, k)], ns = snownumber[i0(i, k)];
        mom1[i - 1] = 0.0;
        if (ni > thresholds::ni_small && qcf2_work[i1(i, k)] > mprog_min) {
          const double lami = frpow(ipcx * ni / qcf2_work[i1(i, k)] * gam_1_imu_id / gam_1_imu, 1 / ipdx);
          mom1[i - 1] = rho_air[i - 1] * (ni / lami);
        }
        if (ns > thresholds::ns_small && qcf_work[i1(i, k)] > mprog_min) {
          const double lams = frpow(spcx * ns / qcf_work[i1(i, k)] * gam_1_smu_sd / gam_1_smu, 1 / spdx);
          mom1[i - 1] = mom1[i - 1] + rho_air[i - 1] * (ns / lams);
        }
      }
    } else {
      lsp_moments(rl, rho_air.data(), t_local2d.data(), &qcf_work[i1(1, k)], &cff_inv[i1(1, k)], cx[84], mom1.data());
    }

    for (int i = 1; i <= rl; ++i) {
      const std::size_t x = i1(i, k), y = i0(i, k);
      const double pk = p_layer_centres[y];
      if (q_local2d[i - 1] > mp_smallnum && t_local2d[i - 1] < t_limit && bl_w_var[x] > 1e-12) {
        const double ql = q_local2d[i - 1], tl = t_local2d[i - 1];
        double rhice = ql / qsi_2d[i - 1];
        double siw = (qsw_2d[i - 1] / qsi_2d[i - 1]) - 1.0;
        double ei = qsi_2d[i - 1] * pk / (qsi_2d[i - 1] + repsilon);

        double t_corr = (frpow(tl / zerodegc, cpwr)) * (tcor1 / (tl + tcor2));
        double p_corr = (pref / pk);
        double dv = air_diffusivity0 * t_corr * p_corr;
        double ka = air_conductivity0 * t_corr;

        double bi_l = 1.0 / ql + fipow(lc + lf, 2) / (cp * rv * fipow(tl, 2));
        double Ai = 1.0 / (mphys_ice_mod::rhoi * fipow(lc + lf, 2) / (ka * rv * fipow(tl, 2)) +
                           mphys_ice_mod::rhoi * rv * tl / (ei * dv));

        // (with CASIM, 1.0 stands for the capacitance constp(35))
        double b0 = l_casim ? 4.0 * pi * 1.0 * mphys_ice_mod::rhoi * Ai / rho_air[i - 1]
                            : 4.0 * pi * constp[35] * mphys_ice_mod::rhoi * Ai / rho_air[i - 1];

        double aa = (g / (r * tl) * ((lc + lf) * r / (cp * rv * tl) - 1.0));

        double dz_scal = mp_dz_scal * deltaz[x];

        disprate[x] = 2.0 * frpow(bl_w_var[x], 1.5) / (mp_czero * dz_scal);

        double tau_d_work = 2.0 * bl_w_var[x] / (disprate[x] * mp_czero);

        inv_prt[x] = bi_l * b0 * mom1[i - 1];

        inv_mt[x] = frpow(disprate[x] / fipow(dz_scal, 2), mp_one_third);

        double fac = 1.0 / (inv_prt[x] + inv_mt[x]);

        sigma2_s[x] = 0.5 * fipow(aa, 2) * std::sqrt(bl_w_var[x]) * dz_scal * fac;

        si_avg[x] = (rhice - 1.0) * inv_mt[x] * fac;

        if (siw > siw_lim && aa > mp_smallnum && tau_d_work <= mp_tau_lim) {
          tau_d[x] = tau_d_work;

          double four_root_sigmas = 4 * std::sqrt(sigma2_s[x]);
          double fac2 = std::sqrt(2 * pi * sigma2_s[x]);
          double deltas = four_root_sigmas / nbins_mp;

          for (int ibin = 0; ibin <= nbins_mp - 1; ++ibin) {
            double sice = siw + ibin * deltas;
            double qv_excess = qsi_2d[i - 1] * ibin * deltas;

            double fdist;
            if (std::fabs(sice - si_avg[x]) <= four_root_sigmas) {
              fdist = std::exp(-(fipow(sice - si_avg[x], 2) / (2 * sigma2_s[x]))) / fac2;
            } else {
              fdist = 0.0;
            }

            qcl_mpt[x] = qcl_mpt[x] + qv_excess * fdist * deltas;
            dcfl_mp[x] = dcfl_mp[x] + fdist * deltas;
          }

          if (cfl_work[x] < mp_smallnum || !l_subgrid_cfl_mp_by_erosion) {
            qcl_mpt[x] = fmin2(qcl_mpt[x], q_n[y] - qcl_inc[y]);

            qcl_inc[y] = qcl_inc[y] + qcl_mpt[x];
            q_inc[y] = q_inc[y] - qcl_mpt[x];
            t_inc[x] = t_inc[x] + lc * qcl_mpt[x] / cp;

            cfl_inc[y] = fmin2(cfl_inc[y] + dcfl_mp[x], 1.0 - cfl_n[y]);

            cf_inc[y] = fmin2(cf_inc[y] + dcfl_mp[x], 1.0 - cf_n[y]);

            qcl_work[x] = qcl_work[x] + qcl_mpt[x];
            q_work[x] = q_work[x] - qcl_mpt[x];
            t_work[x] = t_work[x] + lc * qcl_mpt[x] / cp;

            cfl_work[x] = fmin2(cfl_work[x] + dcfl_mp[x], 1.0);

            cf_work[x] = fmin2(cf_work[x] + dcfl_mp[x], 1.0);
          } else {
            dqcl_mp[x] = qcl_mpt[x] - qcl_work[x];
          }
        } else if (tau_d_work > mp_tau_lim) {
          tau_d[x] = -1.0;  // Flag for tau_d limit exceeded
        }
      }
    }
  }
}

}  // namespace lfric::physics
