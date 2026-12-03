// mphys_turb_gen_mixed_phase (UM large_scale_precipitation/mphys_turb_gen_mixed_phase.f90).
#include "physics/um/mphys_turb_gen_mixed_phase.hpp"

#include <cmath>
#include <stdexcept>
#include <vector>

#include "physics/fortran.hpp"
#include "physics/um/lsp_moments.hpp"
#include "physics/um/modules/conversions_mod.hpp"
#include "physics/um/modules/free_tracers_inputs_mod.hpp"
#include "physics/um/modules/gen_phys_inputs_mod.hpp"
#include "physics/um/modules/lsp_dif_mod.hpp"
#include "physics/um/modules/mphys_constants_mod.hpp"
#include "physics/um/modules/mphys_ice_mod.hpp"
#include "physics/um/modules/mphys_inputs_mod.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"
#include "physics/um/modules/water_constants_mod.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics {

// mphys_turb_gen_mixed_phase
void mphys_turb_gen_mixed_phase(double* q_work, double* t_work, double* qcl_work, double* qcf_work, double* q_inc,
                                double* qcl_inc, double* cfl_inc, double* cf_inc, double* t_inc, double* dqcl_mp,
                                int bl_levels, const double* bl_w_var, double* cff_work, double* cfl_work,
                                double* cf_work, const double* q_n, const double* cfl_n, const double* cf_n,
                                const double* p_layer_centres, const double* rhodz_dry, const double* rhodz_moist,
                                const double* deltaz, double* qcl_mpt, double* tau_d, double* inv_prt,
                                double* disprate, double* inv_mt, double* si_avg, double* dcfl_mp,
                                double* sigma2_s, int model_levels) {
  using namespace mphys_inputs_mod;
  using namespace mphys_constants_mod;
  using namespace planet_constants_mod;
  using namespace lsp_dif_mod;
  using conversions_mod::pi;
  using conversions_mod::zerodegc;
  using water_constants_mod::lc;
  using water_constants_mod::lf;

  // tdims: row_length = rows = 1
  const int k_end = model_levels;
  const int nbins_mp = 100;
  const bool l_subgrid_cfl_mp_by_erosion = false;

  if (l_casim) throw std::runtime_error("mphys_turb_gen_mixed_phase: l_casim not ported");
  if (!gen_phys_inputs_mod::l_mr_physics) throw std::runtime_error("mphys_turb_gen_mixed_phase: l_mr_physics=.false. not ported");
  if (free_tracers_inputs_mod::l_wtrac) throw std::runtime_error("mphys_turb_gen_mixed_phase: l_wtrac not ported");
  // l_rp2 .and. i_rp_scheme == i_rp2b (stochastic physics random parameters) is off in this configuration.

  double t_local2d, q_local2d, qsi_2d, qsw_2d, mom1, rho_air, rho_dry;
  std::vector<double> cff_inv(k_end + 1);

  double t_limit = zerodegc - 0.01;
  double siw_lim = mp_smallnum;

  for (int k = 1; k <= k_end; ++k) {
    dqcl_mp[k - 1] = 0.0;
    qcl_mpt[k - 1] = 0.0;
    tau_d[k - 1] = -2.0;  // To isolate points where the scheme is not used.
    inv_prt[k - 1] = 0.0;
    disprate[k - 1] = 0.0;
    inv_mt[k - 1] = 0.0;
    si_avg[k - 1] = 0.0;
    dcfl_mp[k - 1] = 0.0;
    sigma2_s[k - 1] = 0.0;
  }

  for (int k = 1; k <= bl_levels - 1; ++k) {
    q_local2d = q_work[k - 1];
    t_local2d = t_work[k - 1];

    rho_dry = rhodz_dry[k - 1] / deltaz[k - 1];
    rho_air = rho_dry;
    (void)rhodz_moist;

    cff_inv[k] = 1.0 / fmax2(cff_work[k - 1], 0.001);

    qsat_mix(&qsi_2d, &t_local2d, &p_layer_centres[k], 1);
    qsat_wat_mix(&qsw_2d, &t_local2d, &p_layer_centres[k], 1);

    lsp_moments(1, &rho_air, &t_local2d, &qcf_work[k - 1], &cff_inv[k], cx[84], &mom1);

    if (q_local2d > mp_smallnum && t_local2d < t_limit && bl_w_var[k - 1] > 1e-12) {
      double rhice = q_local2d / qsi_2d;
      double siw = (qsw_2d / qsi_2d) - 1.0;
      double ei = qsi_2d * p_layer_centres[k] / (qsi_2d + repsilon);

      double t_corr = (frpow(t_local2d / zerodegc, cpwr)) * (tcor1 / (t_local2d + tcor2));
      double p_corr = (pref / p_layer_centres[k]);
      double dv = air_diffusivity0 * t_corr * p_corr;
      double ka = air_conductivity0 * t_corr;

      double bi_l = 1.0 / q_local2d + fipow(lc + lf, 2) / (cp * rv * fipow(t_local2d, 2));
      double Ai = 1.0 / (mphys_ice_mod::rhoi * fipow(lc + lf, 2) / (ka * rv * fipow(t_local2d, 2)) +
                         mphys_ice_mod::rhoi * rv * t_local2d / (ei * dv));

      double b0 = 4.0 * pi * constp[35] * mphys_ice_mod::rhoi * Ai / rho_air;

      double aa = (g / (r * t_local2d) * ((lc + lf) * r / (cp * rv * t_local2d) - 1.0));

      double dz_scal = mp_dz_scal * deltaz[k - 1];

      disprate[k - 1] = 2.0 * frpow(bl_w_var[k - 1], 1.5) / (mp_czero * dz_scal);

      double tau_d_work = 2.0 * bl_w_var[k - 1] / (disprate[k - 1] * mp_czero);

      inv_prt[k - 1] = bi_l * b0 * mom1;

      inv_mt[k - 1] = frpow(disprate[k - 1] / fipow(dz_scal, 2), mp_one_third);

      double fac = 1.0 / (inv_prt[k - 1] + inv_mt[k - 1]);

      sigma2_s[k - 1] = 0.5 * fipow(aa, 2) * std::sqrt(bl_w_var[k - 1]) * dz_scal * fac;

      si_avg[k - 1] = (rhice - 1.0) * inv_mt[k - 1] * fac;

      if (siw > siw_lim && aa > mp_smallnum && tau_d_work <= mp_tau_lim) {
        tau_d[k - 1] = tau_d_work;

        double four_root_sigmas = 4 * std::sqrt(sigma2_s[k - 1]);
        double fac2 = std::sqrt(2 * pi * sigma2_s[k - 1]);
        double deltas = four_root_sigmas / nbins_mp;

        for (int ibin = 0; ibin <= nbins_mp - 1; ++ibin) {
          double sice = siw + ibin * deltas;
          double qv_excess = qsi_2d * ibin * deltas;

          double fdist;
          if (std::fabs(sice - si_avg[k - 1]) <= four_root_sigmas) {
            fdist = std::exp(-(fipow(sice - si_avg[k - 1], 2) / (2 * sigma2_s[k - 1]))) / fac2;
          } else {
            fdist = 0.0;
          }

          qcl_mpt[k - 1] = qcl_mpt[k - 1] + qv_excess * fdist * deltas;
          dcfl_mp[k - 1] = dcfl_mp[k - 1] + fdist * deltas;
        }

        if (cfl_work[k - 1] < mp_smallnum || !l_subgrid_cfl_mp_by_erosion) {
          qcl_mpt[k - 1] = fmin2(qcl_mpt[k - 1], q_n[k] - qcl_inc[k]);

          qcl_inc[k] = qcl_inc[k] + qcl_mpt[k - 1];
          q_inc[k] = q_inc[k] - qcl_mpt[k - 1];
          t_inc[k - 1] = t_inc[k - 1] + lc * qcl_mpt[k - 1] / cp;

          cfl_inc[k] = fmin2(cfl_inc[k] + dcfl_mp[k - 1], 1.0 - cfl_n[k]);

          cf_inc[k] = fmin2(cf_inc[k] + dcfl_mp[k - 1], 1.0 - cf_n[k]);

          qcl_work[k - 1] = qcl_work[k - 1] + qcl_mpt[k - 1];
          q_work[k - 1] = q_work[k - 1] - qcl_mpt[k - 1];
          t_work[k - 1] = t_work[k - 1] + lc * qcl_mpt[k - 1] / cp;

          cfl_work[k - 1] = fmin2(cfl_work[k - 1] + dcfl_mp[k - 1], 1.0);

          cf_work[k - 1] = fmin2(cf_work[k - 1] + dcfl_mp[k - 1], 1.0);
        } else {
          dqcl_mp[k - 1] = qcl_mpt[k - 1] - qcl_work[k - 1];
        }
      } else if (tau_d_work > mp_tau_lim) {
        tau_d[k - 1] = -1.0;  // Flag for tau_d limit exceeded
      }
    }
  }
}

}  // namespace lfric::physics
