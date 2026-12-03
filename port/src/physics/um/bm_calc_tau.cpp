// bm_calc_tau (UM large_scale_cloud/bm_calc_tau.f90): time scales for the bimodal cloud scheme.
#include "physics/um/bm_calc_tau.hpp"

#include <cmath>
#include <stdexcept>
#include <vector>

#include "physics/fortran.hpp"
#include "physics/um/lsp_moments.hpp"
#include "physics/um/modules/cloud_inputs_mod.hpp"
#include "physics/um/modules/conversions_mod.hpp"
#include "physics/um/modules/gen_phys_inputs_mod.hpp"
#include "physics/um/modules/lsp_dif_mod.hpp"
#include "physics/um/modules/mphys_constants_mod.hpp"
#include "physics/um/modules/mphys_ice_mod.hpp"
#include "physics/um/modules/mphys_inputs_mod.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"
#include "physics/um/modules/water_constants_mod.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics {

// bm_calc_tau
void bm_calc_tau(int row_length, int nlayers, const double* q, const double* theta, const double* exner_theta,
                 const double* qcf, int bl_levels, const double* cff, const double* p_theta_levels,
                 const double* bl_w_var, const double* elm, const double* mix_len_bm, const double* rho_dry,
                 const double* rho_moist, const double* /*icenumber*/, const double* /*snownumber*/,
                 double* tau_dec, double* tau_hom, double* tau_mph, const double* /*qcf2*/) {
  using namespace mphys_constants_mod;
  using namespace lsp_dif_mod;
  using namespace water_constants_mod;
  using conversions_mod::pi;
  using mphys_ice_mod::rhoi;
  using mphys_inputs_mod::l_casim;
  using mphys_inputs_mod::mp_czero;
  using mphys_inputs_mod::mp_tau_lim;
  using planet_constants_mod::cp;
  using planet_constants_mod::pref;
  using planet_constants_mod::repsilon;
  const double rv = planet_constants_mod::gas_constant_h2o;

  // l_rp2 with i_rp2b (stochastic physics) is not ported: the case runs with stochastic_physics='none'.
  if (l_casim) throw std::runtime_error("bm_calc_tau: l_casim (CASIM) not ported");

  constexpr double b1 = 24.0;
  const int nI = row_length;
  const int I0 = 0;  // i_start = 1 -> index 0
  auto ix = [nI](int i, int k) { return i + nI * (k - 1); };  // (i,1,k), i 0-based, k 1-based

  std::vector<double> q_local2d(nI), t_local2d(nI), qcf_local2d(nI), mom1(nI), rho_air(nI);
  std::vector<double> cff_inv(std::size_t(nI) * bl_levels);
  double qsi = 0.0, ei, t_corr, p_corr, dv, ka, bi, ai, b0, qkw, dissp, mix_len;

  for (int k = 1; k <= nlayers; ++k)
    for (int i = I0; i < nI; ++i) {
      // Initialise time scales
      tau_mph[ix(i, k)] = 1.0e-6;
      tau_dec[ix(i, k)] = 1.0e-6;
      tau_hom[ix(i, k)] = 1.0e-6;
    }

  // .not. l_casim: the casim parameters are 0.0 and not used again below.

  for (int k = 1; k <= bl_levels; ++k) {
    for (int i = I0; i < nI; ++i) {
      // Calculate decorrelation and homogenisation time scales
      if (bl_w_var[ix(i, k)] > 1.0e-12 && k < bl_levels) {
        qkw = std::sqrt(3.0 * bl_w_var[ix(i, k)]);

        if (cloud_inputs_mod::i_bm_ez_opt == cloud_inputs_mod::i_bm_ez_entpar) {
          mix_len = mix_len_bm[ix(i, k)];
        } else {
          // NOTE: elm is defined on levels k+1
          mix_len = elm[i + nI * k];  // elm(i,1,k+1)
        }

        // Calculate eddy dissipation rate as in Mellor-Yamada(1982) scheme.
        dissp = frpow(qkw, 3.0) / (b1 * mix_len);

        tau_dec[ix(i, k)] = 2.0 * bl_w_var[ix(i, k)] / (dissp * mp_czero);
        tau_hom[ix(i, k)] = frpow(frpow(mix_len, 2.0) / dissp, mp_one_third);

        if (!(cloud_inputs_mod::i_bm_ez_opt == cloud_inputs_mod::i_bm_ez_entpar)) {
          tau_dec[ix(i, k)] = fmin2(tau_dec[ix(i, k)], mp_tau_lim);
          tau_hom[ix(i, k)] = fmin2(tau_hom[ix(i, k)], mp_tau_lim);
        }
      }

      // Store and modify values of q and T for mixed phase calculation
      q_local2d[i] = q[ix(i, k)];
      t_local2d[i] = theta[ix(i, k)] * exner_theta[ix(i, k)];
      qcf_local2d[i] = qcf[ix(i, k)];

      // dry air density
      if (gen_phys_inputs_mod::l_mr_physics) {
        rho_air[i] = rho_dry[ix(i, k)];
      } else {
        rho_air[i] = rho_moist[ix(i, k)];
        q_local2d[i] = rho_air[i] * q_local2d[i] / rho_dry[ix(i, k)];
      }

      cff_inv[std::size_t(i) + std::size_t(nI) * (k - 1)] = 1.0 / fmax2(cff[ix(i, k)], 0.001);
    }

    // Call lsp_moments row by row (.not. l_casim)
    lsp_moments(nI, rho_air.data(), t_local2d.data(), qcf_local2d.data(),
                &cff_inv[std::size_t(nI) * (k - 1)], cx[84], mom1.data());

    for (int i = I0; i < nI; ++i) {
      // First statement in if test catches any -ve qv from pc2
      if (q_local2d[i] > mp_smallnum && qcf_local2d[i] > 0.0) {
        qsat_mix(&qsi, &t_local2d[i], &p_theta_levels[i + nI * k], 1);

        ei = qsi * p_theta_levels[i + nI * k] / (qsi + repsilon);

        // Pressure and temperature corrections:
        t_corr = frpow(t_local2d[i] / tm, cpwr) * (tcor1 / (t_local2d[i] + tcor2));
        p_corr = (pref / p_theta_levels[i + nI * k]);

        dv = air_diffusivity0 * t_corr * p_corr;
        ka = air_conductivity0 * t_corr;

        bi = 1.0 / q_local2d[i] + fipow(lc + lf, 2) / (cp * rv * fipow(t_local2d[i], 2));

        ai = 1.0 / (rhoi * fipow(lc + lf, 2) / (ka * rv * fipow(t_local2d[i], 2)) +
                    rhoi * rv * t_local2d[i] / (ei * dv));

        b0 = 4.0 * pi * constp[35] * rhoi * ai / rho_air[i];

        tau_mph[ix(i, k)] = fmin2(1.0 / fmax2(bi * b0 * mom1[i], 1.0e-6), mp_tau_lim);
      }
    }
  }
}

}  // namespace lfric::physics
