// ls_ppn (UM large_scale_precipitation/ls_ppn.f90).
// Ported: the LFRic settings (see ls_ppnc): prognostic rain, graupel, the prognostic precipitation
// fraction, no second ice prognostic, no diagnostics, no water tracers.
#include "support/scratch_alloc.hpp"
#include "science/physics_schemes/um/ls_ppn.hpp"

#include <cfloat>
#include <stdexcept>
#include <vector>

#include "support/fortran.hpp"
#include "science/physics_schemes/um/lspcon-lspcon3c.hpp"
#include "science/physics_schemes/um/ls_ppnc.hpp"
#include "science/physics_schemes/um/lsp_taper_ndrop.hpp"
#include "science/physics_schemes/um/modules/free_tracers_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/lsprec_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_constants_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"
#include "jules/host/stochastic_physics_run_mod.hpp"
#include "science/physics_schemes/um/mphys_air_density_mod.hpp"

namespace lfric::physics {

// ls_ppn
void ls_ppn(LsPpnArgs& a) {
  using mphys_inputs_mod::l_mcr_precfrac;
  using mphys_inputs_mod::l_mcr_qcf2;
  using mphys_inputs_mod::l_mcr_qgraup;
  using mphys_inputs_mod::l_mcr_qrain;
  using mphys_inputs_mod::l_warm_new;
  using mphys_inputs_mod::niters_mp;
  const int ni = a.ni, nz = a.nz;
  constexpr double cfmin = 1.0e-3;
  if (free_tracers_inputs_mod::l_wtrac) throw std::runtime_error("ls_ppn: l_wtrac not ported");
  if (l_mcr_qcf2) throw std::runtime_error("ls_ppn: l_mcr_qcf2 not ported");
  if (!l_mcr_qrain) throw std::runtime_error("ls_ppn: .not. l_mcr_qrain not ported");

  using namespace mphys_constants_mod;
  if (l_calc_mp_const || stochastic_physics_run_mod::m_ci_rp[stochastic_physics_run_mod::rp_idx - 1] != m_ci_sav ||
      (stochastic_physics_run_mod::l_rp2 && stochastic_physics_run_mod::i_rp_scheme == stochastic_physics_run_mod::i_rp2b &&
       mphys_inputs_mod::x1r != stochastic_physics_run_mod::x1r_rp[stochastic_physics_run_mod::rp_idx - 1])) {
    lspcon();
    lsprec_mod::lsprec_set_reals();
  }

  mphys_air_density(ni, nz, a.r_theta_levels, a.r_rho_levels, a.rho_dry, a.rho_r2, a.rhodz_dry, a.rhodz_moist,
                    a.deltaz);

  lsp_taper_ndrop(ni, nz, a.ukca_cdnc, a.n_drop_tpr);

  svec<double> lsrain_mean(ni), lssnow_mean(ni), cf_max(ni), lsrain(ni), lssnow(ni), lssnow2(ni),
      lsgraup(ni), droplet_flux(ni), cttemp(ni), rainfrac(ni), rainfrac_impr(ni), frac_ice_above(ni),
      precfrac_fall(ni), vfall(ni), vfall2(ni), vfall_rain(ni), vfall_graup(ni);
  svec<int> ix(ni);
  svec<char> l_use_gridbox(ni);
  const bool l_3ddiag = true;  // lspice_dim1 = tdims%i_len, lspice_dim3 = tdims%k_end

  for (int i = 1; i <= ni; ++i) {
    lsrain_mean[i - 1] = 0.0;
    lssnow_mean[i - 1] = 0.0;
    a.lsgraup_mean[i - 1] = 0.0;
  }
  for (int k = 1; k <= nz; ++k) {
    for (int i = 1; i <= ni; ++i) {
      const std::size_t c = std::size_t(i - 1) + std::size_t(ni) * (k - 1);
      a.lsrain3d[c] = 0.0;
      a.lssnow3d[c] = 0.0;
      a.lsgraup3d[c] = 0.0;
      a.rainfrac3d[c] = 0.0;
    }
  }
  for (int i = 0; i < a.land_points; ++i) a.ls_rainfrac[i] = 0.0;
  const double one_over_niters_mp = 1.0 / niters_mp;

  auto K = [&](int i, int k) { return std::size_t(i - 1) + std::size_t(ni) * (k - 1); };

  for (int it = 1; it <= niters_mp; ++it) {
    for (int i = 1; i <= ni; ++i) {
      const int j = i - 1;
      lsrain[j] = 0.0;
      lssnow[j] = 0.0;
      lssnow2[j] = 0.0;
      lsgraup[j] = 0.0;
      droplet_flux[j] = 0.0;
      cttemp[j] = 0.0;
      rainfrac[j] = 0.0;
      rainfrac_impr[j] = 0.0;
      precfrac_fall[j] = 0.0;
      frac_ice_above[j] = 0.0;
      vfall[j] = 0.0;
      vfall2[j] = 0.0;
      vfall_rain[j] = 0.0;
      vfall_graup[j] = 0.0;
      cf_max[j] = -DBL_MAX;
    }
    for (int k = 1; k <= nz; ++k)
      for (int i = 1; i <= ni; ++i) a.n_drop_3d[K(i, k)] = 0.0;

    for (int k = nz; k >= 1; --k) {
      for (int i = 1; i <= ni; ++i) {
        const int j = i - 1;
        double work = a.qcf[K(i, k)];
        work = work + a.qrain[K(i, k)];
        if (l_mcr_qgraup) work = work + a.qgraup[K(i, k)] + lsgraup[j];
        work = work + droplet_flux[j];
        if (a.cfl[K(i, k)] > cfmin || (lsrain[j] + lssnow[j]) > 0.0 || work > 0.0) {
          l_use_gridbox[j] = true;
        } else {
          l_use_gridbox[j] = false;
        }
      }

      if (!l_mcr_precfrac) {
        for (int i = 1; i <= ni; ++i) rainfrac_impr[i - 1] = rainfrac[i - 1];
        for (int i = 1; i <= ni; ++i) {
          const int j = i - 1;
          if (k != nz) cf_max[j] = fmax2(cf_max[j], a.cf[K(i, k + 1)]);
          if (a.qrain[K(i, k)] > 0.0) {
            if (rainfrac_impr[j] == 0.0) rainfrac_impr[j] = fmax2(a.cf[K(i, k)], cf_max[j]);
            if (rainfrac_impr[j] == 0.0) {
              rainfrac_impr[j] = 0.5;
            } else if (rainfrac_impr[j] <= 0.01) {
              rainfrac_impr[j] = 0.01;
            }
          }
        }
        if (l_warm_new) {
          for (int i = 1; i <= ni; ++i) rainfrac[i - 1] = rainfrac_impr[i - 1];
        }
      }

      int n = 0;
      for (int i = 1; i <= ni; ++i) {
        if (l_use_gridbox[i - 1]) {
          n = n + 1;
          ix[n - 1] = i;
        }
      }

      if (n > 0) {
        const int kp1 = (k == nz) ? k : k + 1;
        const std::size_t o = std::size_t(ni) * (k - 1);
        LsPpncArgs c;
        c.level = k;
        c.ix = ix.data();
        c.n = n;
        c.ni = ni;
        c.lsrain = lsrain.data();
        c.lssnow = lssnow.data();
        c.lssnow2 = lssnow2.data();
        c.lsgraup = lsgraup.data();
        c.droplet_flux = droplet_flux.data();
        c.cf = a.cf + o;
        c.cfl = a.cfl + o;
        c.cff = a.cff + o;
        c.qcf = a.qcf + o;
        c.qcl = a.qcl + o;
        c.tnuc_new = a.tnuc_new + o;
        c.praut = a.praut ? a.praut + o : nullptr;
        c.pracw = a.pracw ? a.pracw + o : nullptr;
        c.piacw = a.piacw ? a.piacw + o : nullptr;
        c.psacw = a.psacw ? a.psacw + o : nullptr;
        c.dbz_tot = a.dbz_tot ? a.dbz_tot + o : nullptr;
        c.t = a.t + o;
        c.qcf2 = a.qcf2 + o;
        c.qrain = a.qrain + o;
        c.qgraup = a.qgraup + o;
        c.n_drop_tpr = a.n_drop_tpr + o;
        c.n_drop_out = a.n_drop_3d + o;
        c.aerosol = a.aerosol ? a.aerosol + o : nullptr;
        c.hmteff = a.hmteff;
        c.zb = a.zb;
        c.q = a.q + o;
        c.p_theta_levels = a.p_theta_levels + o;
        c.r_theta_levels = a.r_theta_levels;
        c.deltaz = a.deltaz + o;
        c.rhodz_dry = a.rhodz_dry + o;
        c.rhodz_moist = a.rhodz_moist + o;
        c.rhcrit = a.rhcrit + (k - 1);
        c.f_arr = a.f_arr + std::size_t(3) * ni * (k - 1);
        c.cos_theta_latitude = a.cos_theta_latitude;
        c.vfall = vfall.data();
        c.vfall2 = vfall2.data();
        c.vfall_rain = vfall_rain.data();
        c.vfall_graup = vfall_graup.data();
        c.frac_ice_above = frac_ice_above.data();
        c.cttemp = cttemp.data();
        c.rainfrac = rainfrac.data();
        c.rainfrac_impr = rainfrac_impr.data();
        c.precfrac_k = a.precfrac ? a.precfrac + o : nullptr;
        c.precfrac_fall = precfrac_fall.data();
        c.niters_mp = niters_mp;
        c.uk = a.u_on_p + o;
        c.vk = a.v_on_p + o;
        c.ukp1 = a.u_on_p + std::size_t(ni) * (kp1 - 1);
        c.vkp1 = a.v_on_p + std::size_t(ni) * (kp1 - 1);
        ls_ppnc(c);
      }

      if (l_3ddiag) {
        for (int i = 1; i <= ni; ++i) {
          const int j = i - 1;
          a.lsrain3d[K(i, k)] = a.lsrain3d[K(i, k)] + (lsrain[j] + droplet_flux[j]) * one_over_niters_mp;
          a.lssnow3d[K(i, k)] =
              a.lssnow3d[K(i, k)] + (lssnow[j] + lssnow2[j] + lsgraup[j]) * one_over_niters_mp;
          a.lsgraup3d[K(i, k)] = a.lsgraup3d[K(i, k)] + (lsgraup[j] * one_over_niters_mp);
          a.rainfrac3d[K(i, k)] = a.rainfrac3d[K(i, k)] + rainfrac[j] * one_over_niters_mp;
        }
      }
    }

    if (a.l_var_rainfrac) {
      for (int k = 1; k <= a.land_points; ++k) {
        const int j_jul = (a.land_index[k - 1] - 1) / ni + 1;
        const int i_jul = a.land_index[k - 1] - (j_jul - 1) * ni;
        if (j_jul != 1) throw std::runtime_error("ls_ppn: rainfrac(i_jul,j_jul) outside the array");
        a.ls_rainfrac[k - 1] = a.ls_rainfrac[k - 1] + rainfrac[i_jul - 1] * one_over_niters_mp;
      }
    }

    for (int i = 1; i <= ni; ++i) {
      const int j = i - 1;
      lsrain_mean[j] = lsrain_mean[j] + (lsrain[j] + droplet_flux[j]) * one_over_niters_mp;
      lssnow_mean[j] = lssnow_mean[j] + (lssnow[j] + lssnow2[j] + lsgraup[j]) * one_over_niters_mp;
      a.lsgraup_mean[j] = a.lsgraup_mean[j] + lsgraup[j] * one_over_niters_mp;
    }
  }

  for (int i = 1; i <= ni; ++i) {
    a.lssnow[i - 1] = lssnow_mean[i - 1];
    a.lsrain[i - 1] = lsrain_mean[i - 1];
  }
}

}  // namespace lfric::physics
