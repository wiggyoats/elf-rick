// mphys_kernel_mod (lfric_atm), ported bit for bit.
//
// The kernel works on all seg_len columns at once (DOMAIN kernel); mphys_alg is wrapped in
// um_sizes_init(ncells) by slow_physics_alg, so the UM routines see tdims%i_len = seg_len.
// Local arrays (seg_len,1,nlayers) are flat vectors with element (i,k) at i-1 + seg_len*(k-1).
//
// Ported: UM microphysics with graupel_scheme 'none' or 'modified', prognostic rain, the prognostic
// precipitation fraction, the prognostic murk (scavenged by the precipitation), no diagnostic output fields.
#include "interfaces/physics_schemes_interface/kernel/mphys.hpp"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

#include "support/column_chunks.hpp"
#include "support/device_physics.hpp"
#include "support/fortran.hpp"
#include "support/kcap.hpp"
#include "science/physics_schemes/um/ls_ppn.hpp"
#include "science/physics_schemes/um/lsp_froude_moist.hpp"
#include "science/physics_schemes/um/lspcon-lspcon3c.hpp"
#include "science/physics_schemes/um/modules/cderived_mod.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/extrusion_config_mod.hpp"
#include "science/physics_schemes/um/modules/fsd_parameters_mod.hpp"
#include "science/physics_schemes/um/modules/lsprec_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_bypass_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_constants_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_diags_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/murk_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/rad_input_mod.hpp"
#include "jules/host/stochastic_physics_run_mod.hpp"
#include "science/physics_schemes/um/modules/timestep_mod.hpp"
#include "science/physics_schemes/um/modules/tuning_segments_mod.hpp"
#ifdef KOKKOS_ENABLE_CUDA
#include "support/dev_column.hpp"
#include "science/physics_schemes/um/mphys_device_gen.hpp"
#endif

namespace lfric::physics {

namespace {
bool jules_hydrology_l_var_rainfrac = false;  // jules_hydrology_mod (set from the namelist)
}

void mphys_code(int32_t nlayers, int32_t seg_len, const double* mv_wth, const double* ml_wth, const double* ms_wth,
                const double* mr_wth, const double* mg_wth, const double* cf_wth, const double* cfl_wth,
                const double* cff_wth, const double* u_in_w3, const double* v_in_w3, const double* theta_in_wth,
                const double* exner_in_wth, const double* wetrho_in_w3, const double* dry_rho_in_w3,
                const double* height_w3, const double* height_wth, const double* cloud_drop_no_conc, double* murk,
                const double* sd_orog, double* dmv_wth, double* dml_wth, double* dms_wth, double* dmr_wth,
                double* dmg_wth, double* ls_rain_2d, double* ls_snow_2d, double* ls_graup_2d, double* lsca_2d,
                double* precfrac, double* ls_rain_3d, double* ls_snow_3d, double* autoconv, double* accretion,
                double* rim_cry, double* rim_agg, double* dtheta, double* dcfl_wth, double* dcff_wth,
                double* dbcf_wth, const double* f_arr_wth, const double* tnuc, double* superc_liq_wth,
                double* superc_rain_wth, double* sfwater, double* sfrain, double* sfsnow, double* refl_tot,
                double* refl_1km, double* conv_ppn_frac, int32_t ndf_wth, int32_t /*undf_wth*/,
                const int32_t* map_wth, int32_t ndf_w3, int32_t /*undf_w3*/, const int32_t* map_w3, int32_t ndf_2d,
                int32_t /*undf_2d*/, const int32_t* map_2d, int32_t ndf_farr, int32_t /*undf_farr*/,
                const int32_t* map_farr) {
  using namespace mphys_inputs_mod;
  using planet_constants_mod::kappa;
  using planet_constants_mod::p_zero;
  const double planet_radius = extrusion_config_mod::planet_radius;
  const double snan = std::numeric_limits<double>::signaling_NaN();

  if (superc_liq_wth || superc_rain_wth || sfwater || sfrain || sfsnow || refl_tot || refl_1km)
    throw std::runtime_error(std::string("mphys: diagnostic output fields not ported:") +
                             (superc_liq_wth ? " superc_liq" : "") + (superc_rain_wth ? " superc_rain" : "") +
                             (sfwater ? " sfwater" : "") + (sfrain ? " sfrain" : "") + (sfsnow ? " sfsnow" : "") +
                             (refl_tot ? " refl_tot" : "") + (refl_1km ? " refl_1km" : ""));
  if (murk_inputs_mod::l_murk_advect && murk == nullptr) throw std::runtime_error("mphys: murk_prognostic without a murk field");
  if (!l_mcr_qrain) throw std::runtime_error("mphys: .not. l_mcr_qrain not ported");
  if (!l_fsd_generator) throw std::runtime_error("mphys: .not. cld_fsd_hill not ported");
  if (cloud_inputs_mod::i_cld_vn == cloud_inputs_mod::i_cld_off) throw std::runtime_error("mphys: i_cld_off not ported");

  const int n1 = seg_len * nlayers, n0 = seg_len * (nlayers + 1);
  // (i,1,k) with k from 1 / from 0
  auto K1 = [&](int i, int k) { return std::size_t(i - 1) + std::size_t(seg_len) * (k - 1); };
  auto K0 = [&](int i, int k) { return std::size_t(i - 1) + std::size_t(seg_len) * k; };
  // map_xxx(1,i), and a 1-based Fortran element (map_xxx(1,i) + k) is x[map + k - 1]
  auto Mw = [&](int i) { return map_wth[std::size_t(i - 1) * ndf_wth]; };
  auto M3 = [&](int i) { return map_w3[std::size_t(i - 1) * ndf_w3]; };
  auto M2 = [&](int i) { return map_2d[std::size_t(i - 1) * ndf_2d]; };
  auto Mf = [&](int i) { return map_farr[std::size_t(i - 1) * ndf_farr]; };

  std::vector<double> u_on_p(n1, snan), v_on_p(n1, snan), q_work(n1, snan), qcl_work(n1, snan), qcf_work(n1, snan),
      deltaz(n1, snan), cfl_work(n1, snan), cff_work(n1, snan), cf_work(n1, snan), rhodz_dry(n1, snan),
      rhodz_moist(n1, snan), t_n(n1, snan), t_work(n1, snan), p_theta_levels(n1, snan), ls_rain3d(n1, snan),
      ls_snow3d(n1, snan), ls_graup3d(n1, snan), rainfrac3d(n1, snan), n_drop_pot(n1, snan), n_drop_3d(n1, snan),
      rho_r2(n1, snan), dry_rho(n1, snan), ukca_cdnc_array(n1, snan), tnuc_new(n1, snan), theta(n1, snan),
      z_rho(n1, snan), z_theta(n1, snan), r_rho_levels(n1, snan), qrain_work(n1, snan), qcf2_work(n1, snan),
      qgraup_work(n1, snan), precfrac_work(n1, snan), r_theta_levels(n0, snan), f_arr(std::size_t(3) * n1, snan);
  std::vector<double> ls_rain(seg_len, snan), ls_snow(seg_len, snan), ls_graup(seg_len, snan), hmteff(seg_len, snan),
      zb(seg_len, snan), cos_theta_latitude(seg_len, snan), ls_rainfrac(seg_len, snan), rhcpt(nlayers, snan);
  std::vector<int> land_index(seg_len);

  for (int i = 1; i <= seg_len; ++i)
    for (int k = 1; k <= nlayers; ++k) ukca_cdnc_array[K1(i, k)] = cloud_drop_no_conc[Mw(i) + k - 1];

  if (l_progn_tnuc)
    for (int i = 1; i <= seg_len; ++i)
      for (int k = 1; k <= nlayers; ++k) tnuc_new[K1(i, k)] = tnuc[Mw(i) + k - 1];

  for (int i = 1; i <= seg_len; ++i) land_index[i - 1] = i;

  for (int i = 1; i <= seg_len; ++i) {
    for (int k = 1; k <= nlayers; ++k) {
      r_rho_levels[K1(i, k)] = height_w3[M3(i) + k - 1 - 1] + planet_radius;
      rho_r2[K1(i, k)] = wetrho_in_w3[M3(i) + k - 1 - 1] * (r_rho_levels[K1(i, k)] * r_rho_levels[K1(i, k)]);
      dry_rho[K1(i, k)] = dry_rho_in_w3[M3(i) + k - 1 - 1];

      u_on_p[K1(i, k)] = u_in_w3[M3(i) + k - 1 - 1];
      v_on_p[K1(i, k)] = v_in_w3[M3(i) + k - 1 - 1];
      t_n[K1(i, k)] = theta_in_wth[Mw(i) + k - 1] * exner_in_wth[Mw(i) + k - 1];
      t_work[K1(i, k)] = t_n[K1(i, k)] + dtheta[Mw(i) + k - 1];

      p_theta_levels[K1(i, k)] = p_zero * frpow(exner_in_wth[Mw(i) + k - 1], 1.0 / kappa);
      q_work[K1(i, k)] = mv_wth[Mw(i) + k - 1] + dmv_wth[Mw(i) + k - 1];
      qcl_work[K1(i, k)] = ml_wth[Mw(i) + k - 1] + dml_wth[Mw(i) + k - 1];
      qcf_work[K1(i, k)] = ms_wth[Mw(i) + k - 1] + dms_wth[Mw(i) + k - 1];
    }
  }

  for (int i = 1; i <= seg_len; ++i)
    for (int k = 0; k <= nlayers; ++k) r_theta_levels[K0(i, k)] = height_wth[Mw(i) + k - 1] + planet_radius;

  // l_mcr_qrain
  for (int i = 1; i <= seg_len; ++i)
    for (int k = 1; k <= nlayers; ++k) qrain_work[K1(i, k)] = mr_wth[Mw(i) + k - 1];

  if (l_mcr_qgraup) {
    for (int i = 1; i <= seg_len; ++i)
      for (int k = 1; k <= nlayers; ++k) qgraup_work[K1(i, k)] = mg_wth[Mw(i) + k - 1];
  }

  if (l_mcr_precfrac) {
    for (int i = 1; i <= seg_len; ++i)
      for (int k = 1; k <= nlayers; ++k) precfrac_work[K1(i, k)] = precfrac[Mw(i) + k - 1];
  }

  // murk_prognostic: the murk, scavenged by ls_ppnc
  std::vector<double> aerosol_work(murk_inputs_mod::l_murk_advect ? n1 : 0, snan);
  if (murk_inputs_mod::l_murk_advect)
    for (int i = 1; i <= seg_len; ++i)
      for (int k = 1; k <= nlayers; ++k) aerosol_work[K1(i, k)] = murk[Mw(i) + k - 1];

  // cld_fsd_hill
  for (int i = 1; i <= seg_len; ++i)
    for (int n = 1; n <= 3; ++n)
      for (int k = 1; k <= nlayers; ++k)
        f_arr[(n - 1) + std::size_t(3) * (i - 1) + std::size_t(3) * seg_len * (k - 1)] =
            f_arr_wth[Mf(i) + (n - 1) * (nlayers + 1) + k - 1];

  for (int i = 1; i <= seg_len; ++i) cos_theta_latitude[i - 1] = 1.0;

  // i_cld_vn /= i_cld_off
  for (int k = 1; k <= nlayers; ++k) {
    for (int i = 1; i <= seg_len; ++i) {
      cf_work[K1(i, k)] = cf_wth[Mw(i) + k - 1] + dbcf_wth[Mw(i) + k - 1];
      cfl_work[K1(i, k)] = cfl_wth[Mw(i) + k - 1] + dcfl_wth[Mw(i) + k - 1];
      cff_work[K1(i, k)] = cff_wth[Mw(i) + k - 1] + dcff_wth[Mw(i) + k - 1];
    }
    rhcpt[k - 1] = cloud_inputs_mod::rhcrit[k];
  }

  // Low-level blocking for the Seeder Feeder scheme
  if (l_orograin) {
    for (int i = 1; i <= seg_len; ++i) {
      zb[i - 1] = 0.0;
      hmteff[i - 1] = sd_orog[M2(i) - 1] * nsigmasf;
    }
    if (l_orograin_block) {
      for (int i = 1; i <= seg_len; ++i) {
        for (int k = 1; k <= nlayers; ++k) {
          theta[K1(i, k)] = theta_in_wth[Mw(i) + k - 1];
          z_rho[K1(i, k)] = r_rho_levels[K1(i, k)] - r_theta_levels[K0(i, 0)];
          z_theta[K1(i, k)] = r_theta_levels[K0(i, k)] - r_theta_levels[K0(i, 0)];
        }
      }
      lsp_froude_moist(nlayers, seg_len, u_on_p.data(), v_on_p.data(), theta.data(), z_rho.data(), z_theta.data(),
                       hmteff.data(), zb.data());
    }
  } else {
    // needed so the conversion to single precision works
    for (int i = 1; i <= seg_len; ++i) {
      zb[i - 1] = 0.0;
      hmteff[i - 1] = 0.0;
    }
  }

  LsPpnArgs a;
  a.ni = seg_len;
  a.nz = nlayers;
  a.p_theta_levels = p_theta_levels.data();
  a.deltaz = deltaz.data();
  a.r_theta_levels = r_theta_levels.data();
  a.r_rho_levels = r_rho_levels.data();
  a.cf = cf_work.data();
  a.cfl = cfl_work.data();
  a.cff = cff_work.data();
  a.precfrac = l_mcr_precfrac ? precfrac_work.data() : nullptr;
  a.rhcrit = rhcpt.data();
  a.f_arr = f_arr.data();
  a.cos_theta_latitude = cos_theta_latitude.data();
  a.rho_r2 = rho_r2.data();
  a.rho_dry = dry_rho.data();
  a.q = q_work.data();
  a.qcf = qcf_work.data();
  a.qcl = qcl_work.data();
  a.qcf2 = qcf2_work.data();
  a.qrain = qrain_work.data();
  a.qgraup = qgraup_work.data();
  a.t = t_work.data();
  a.u_on_p = u_on_p.data();
  a.v_on_p = v_on_p.data();
  a.ukca_cdnc = ukca_cdnc_array.data();
  a.lsrain = ls_rain.data();
  a.lssnow = ls_snow.data();
  a.lsgraup_mean = ls_graup.data();
  a.lsrain3d = ls_rain3d.data();
  a.lssnow3d = ls_snow3d.data();
  a.lsgraup3d = ls_graup3d.data();
  a.rainfrac3d = rainfrac3d.data();
  a.n_drop_tpr = n_drop_pot.data();
  a.n_drop_3d = n_drop_3d.data();
  a.rhodz_dry = rhodz_dry.data();
  a.rhodz_moist = rhodz_moist.data();
  a.ls_rainfrac = ls_rainfrac.data();
  a.land_index = land_index.data();
  a.land_points = seg_len;
  a.l_var_rainfrac = true;
  a.hmteff = hmteff.data();
  a.zb = zb.data();
  a.tnuc_new = tnuc_new.data();
  // process rate diagnostics UKCA asks for (mphys_diags_mod): zero, then the level values ls_ppnc scatters
  using namespace mphys_diags_mod;
  std::vector<double> praut(l_praut_diag ? n1 : 0, 0.0), pracw(l_pracw_diag ? n1 : 0, 0.0),
      piacw(l_piacw_diag ? n1 : 0, 0.0), psacw(l_psacw_diag ? n1 : 0, 0.0);
  a.praut = l_praut_diag ? praut.data() : nullptr;
  a.pracw = l_pracw_diag ? pracw.data() : nullptr;
  a.piacw = l_piacw_diag ? piacw.data() : nullptr;
  a.psacw = l_psacw_diag ? psacw.data() : nullptr;
  a.l_var_rainfrac = jules_hydrology_l_var_rainfrac;
  a.aerosol = murk_inputs_mod::l_murk_advect ? aerosol_work.data() : nullptr;
  ls_ppn(a);
  const std::pair<bool, std::pair<double*, const std::vector<double>*>> rate_out[] = {
      {l_praut_diag, {autoconv, &praut}}, {l_pracw_diag, {accretion, &pracw}},
      {l_piacw_diag, {rim_cry, &piacw}}, {l_psacw_diag, {rim_agg, &psacw}}};
  for (const auto& [on, f] : rate_out)
    if (on)
      for (int i = 1; i <= seg_len; ++i)
        for (int k = 1; k <= nlayers; ++k) f.first[Mw(i) + k - 1] = (*f.second)[K1(i, k)];

  for (int i = 1; i <= seg_len; ++i) {
    for (int k = 1; k <= nlayers; ++k) {
      dtheta[Mw(i) + k - 1] = (t_work[K1(i, k)] - t_n[K1(i, k)]) / exner_in_wth[Mw(i) + k - 1];
      dmv_wth[Mw(i) + k - 1] = q_work[K1(i, k)] - mv_wth[Mw(i) + k - 1];
      dml_wth[Mw(i) + k - 1] = qcl_work[K1(i, k)] - ml_wth[Mw(i) + k - 1];
      dms_wth[Mw(i) + k - 1] = qcf_work[K1(i, k)] - ms_wth[Mw(i) + k - 1];
    }
  }

  for (int i = 1; i <= seg_len; ++i) {
    dtheta[Mw(i) + 0 - 1] = dtheta[Mw(i) + 1 - 1];
    dmv_wth[Mw(i) + 0 - 1] = dmv_wth[Mw(i) + 1 - 1];
    dml_wth[Mw(i) + 0 - 1] = dml_wth[Mw(i) + 1 - 1];
    dms_wth[Mw(i) + 0 - 1] = dms_wth[Mw(i) + 1 - 1];
  }

  // l_mcr_qrain
  for (int i = 1; i <= seg_len; ++i) {
    dmr_wth[Mw(i) + 0 - 1] = qrain_work[K1(i, 1)] - mr_wth[Mw(i) + 0 - 1];
    for (int k = 1; k <= nlayers; ++k) dmr_wth[Mw(i) + k - 1] = qrain_work[K1(i, k)] - mr_wth[Mw(i) + k - 1];
  }

  if (l_mcr_qgraup) {
    for (int i = 1; i <= seg_len; ++i) {
      dmg_wth[Mw(i) + 0 - 1] = qgraup_work[K1(i, 1)] - mg_wth[Mw(i) + 0 - 1];
      for (int k = 1; k <= nlayers; ++k) dmg_wth[Mw(i) + k - 1] = qgraup_work[K1(i, k)] - mg_wth[Mw(i) + k - 1];
    }
  }

  for (int i = 1; i <= seg_len; ++i) {
    for (int k = 1; k <= nlayers; ++k) {
      dbcf_wth[Mw(i) + k - 1] = cf_work[K1(i, k)] - cf_wth[Mw(i) + k - 1];
      dcfl_wth[Mw(i) + k - 1] = cfl_work[K1(i, k)] - cfl_wth[Mw(i) + k - 1];
      dcff_wth[Mw(i) + k - 1] = cff_work[K1(i, k)] - cff_wth[Mw(i) + k - 1];
    }
    dbcf_wth[Mw(i) + 0 - 1] = dbcf_wth[Mw(i) + 1 - 1];
    dcfl_wth[Mw(i) + 0 - 1] = dcfl_wth[Mw(i) + 1 - 1];
    dcff_wth[Mw(i) + 0 - 1] = dcff_wth[Mw(i) + 1 - 1];

    ls_rain_2d[M2(i) - 1] = ls_rain[i - 1];
    ls_snow_2d[M2(i) - 1] = ls_snow[i - 1];
    ls_graup_2d[M2(i) - 1] = ls_graup[i - 1];
    lsca_2d[M2(i) - 1] = ls_rainfrac[i - 1];
    for (int k = 1; k <= nlayers; ++k) {
      ls_rain_3d[Mw(i) + k - 1] = ls_rain3d[K1(i, k)];
      ls_snow_3d[Mw(i) + k - 1] = ls_snow3d[K1(i, k)];
    }
  }

  // Vertical integral of the qw sink, for comorph_kernel
  if (conv_ppn_frac) {
    for (int i = 1; i <= seg_len; ++i) conv_ppn_frac[M2(i) - 1] = 0.0;
    for (int k = 1; k <= nlayers; ++k) {
      for (int i = 1; i <= seg_len; ++i) {
        const double dqw = (dmv_wth[Mw(i) + k - 1] + dml_wth[Mw(i) + k - 1]) * rhodz_dry[K1(i, k)];
        conv_ppn_frac[M2(i) - 1] = conv_ppn_frac[M2(i) - 1] + fmax2(-dqw, 0.0);
      }
    }
    for (int i = 1; i <= seg_len; ++i) conv_ppn_frac[M2(i) - 1] = conv_ppn_frac[M2(i) - 1] * timestep_mod::recip_timestep;
  }

  if (l_mcr_precfrac) {
    for (int k = 1; k <= nlayers; ++k)
      for (int i = 1; i <= seg_len; ++i) precfrac[Mw(i) + k - 1] = precfrac_work[K1(i, k)];
    for (int i = 1; i <= seg_len; ++i) precfrac[Mw(i) + 0 - 1] = precfrac[Mw(i) + 1 - 1];
  }

  if (murk_inputs_mod::l_murk_advect) {
    for (int k = 1; k <= nlayers; ++k)
      for (int i = 1; i <= seg_len; ++i) murk[Mw(i) + k - 1] = aerosol_work[K1(i, k)];
    for (int i = 1; i <= seg_len; ++i) murk[Mw(i) + 0 - 1] = murk[Mw(i) + 1 - 1];
  }
}


#ifdef KOKKOS_ENABLE_CUDA
namespace mphys_dev {

// One thread per column: the device copy of mphys_code (science/physics_schemes/um/mphys_device_gen.hpp, generated from the
// host code) with seg_len = 1 and the maps offset to the column, the same call the host makes for a chunk of one column.
struct MphysDevice {
  int32_t nlayers, ndf_wth, undf_wth, ndf_w3, undf_w3, ndf_orog, undf_orog, ndf_farr, undf_farr, first;
  const double *mv, *ml, *ms, *mr, *mg, *cf, *cfl, *cff, *u, *v, *theta, *exner, *wetrho, *dryrho, *hw3, *hwth, *cdnc;
  double* murk;
  const double* sd_orog;
  double *dmv, *dml, *dms, *dmr, *dmg, *ls_rain, *ls_snow, *ls_graup, *lsca, *precfrac, *ls_rain3d, *ls_snow3d,
      *dtheta, *dcfl, *dcff, *dbcf;
  const double *f_arr, *tnuc;
  double* conv_ppn_frac;
  const int32_t *map_wth, *map_w3, *map_orog, *map_farr;
  KOKKOS_INLINE_FUNCTION void operator()(const int c) const {
    const int32_t col = first + c;
    mdev::mphys_code(nlayers, 1, mv, ml, ms, mr, mg, cf, cfl, cff, u, v, theta, exner, wetrho, dryrho, hw3, hwth, cdnc,
                     murk, sd_orog, dmv, dml, dms, dmr, dmg, ls_rain, ls_snow, ls_graup, lsca, precfrac, ls_rain3d,
                     ls_snow3d, /*autoconv*/ nullptr, /*accretion*/ nullptr, /*rim_cry*/ nullptr, /*rim_agg*/ nullptr,
                     dtheta, dcfl, dcff, dbcf, f_arr, tnuc, nullptr,
                     nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, conv_ppn_frac, ndf_wth, undf_wth,
                     map_wth + std::size_t(col) * ndf_wth, ndf_w3, undf_w3, map_w3 + std::size_t(col) * ndf_w3, ndf_orog,
                     undf_orog, map_orog + std::size_t(col) * ndf_orog, ndf_farr, undf_farr,
                     map_farr + std::size_t(col) * ndf_farr);
  }
};

}  // namespace mphys_dev

namespace {

// LFRIC_MPHYS_TIMING=1: where the time of the device path goes, summed over the calls and printed to stderr at exit (2: each call
// too). It waits for the device after each part, so the parts do not overlap as they can without it.
class DeviceTiming {
 public:
  enum Part { upload, launch, kernel, copy_back, parts };
  DeviceTiming() {
    const char* e = std::getenv("LFRIC_MPHYS_TIMING");
    level_ = e ? std::atoi(e) : 0;
  }
  ~DeviceTiming() {
    if (level_ > 0 && calls_ > 0) print("total", sum_, calls_, columns_);
  }
  bool on() const { return level_ > 0; }
  void start(const int columns) {
    if (!on()) return;
    for (double& x : now_) x = 0.0;
    now_columns_ = columns;
    last_ = clock::now();
  }
  // The time since the last mark (or start) belongs to `part`; wait: first let the device finish what it was given.
  void mark(const Part part, const bool wait) {
    if (!on()) return;
    if (wait) devphys::wait();
    const auto t = clock::now();
    now_[part] += std::chrono::duration<double>(t - last_).count();
    last_ = t;
  }
  void stop() {
    if (!on()) return;
    for (int i = 0; i < parts; ++i) sum_[i] += now_[i];
    ++calls_;
    columns_ += now_columns_;
    if (level_ > 1) print("call", now_, calls_, now_columns_);
  }

 private:
  using clock = std::chrono::steady_clock;
  static void print(const char* what, const double* s, const long calls, const long columns) {
    std::fprintf(stderr,
                 "mphys device timing: %s %ld (%ld columns): upload %.6f s, launch %.6f s, kernel %.6f s, copy back %.6f s, sum %.6f s\n",
                 what, calls, columns, s[upload], s[launch], s[kernel], s[copy_back],
                 s[upload] + s[launch] + s[kernel] + s[copy_back]);
  }
  int level_ = 0;
  double now_[parts] = {}, sum_[parts] = {};
  long calls_ = 0, columns_ = 0, now_columns_ = 0;
  clock::time_point last_;
};

// The kernel's array arguments on the device. By default each is copied to one block of device memory and the ones the kernel writes
// are copied back, so that the managed pages of the fields stay where they are. LFRIC_MPHYS_STAGE=0 uses the managed fields in place,
// moved to the device and back by prefetches (devphys::Mirror), for comparison.
class DeviceArrays {
 public:
  DeviceArrays(kcap::Record& r, const bool staged) : r_(r), staged_(staged) {}
  void in(const char* name, const double*& p) { add(name, p, r_.get(name).r8(), false); }
  void in(const char* name, const int32_t*& p) { add(name, p, r_.get(name).i4(), false); }
  // Written by the kernel. Copied in too: the kernel sets only the elements of its columns and levels.
  void inout(const char* name, double*& p) { add(name, p, r_.get(name).r8(), true); }
  // Sets every pointer, and starts the copies (they are done before a kernel launched later on Kokkos's stream).
  void upload() {
    if (!staged_) return;
    static devarena::DeviceBuffer buffer;  // (one kernel runs at a time)
    base_ = static_cast<char*>(buffer.get(bytes_));
    for (const Item& a : items_) {
      a.bind(base_ + a.offset);
      copy(base_ + a.offset, a.host, a.bytes);
    }
  }
  // Starts the copies back; the values are on the host after devphys::wait().
  void copy_back() {
    if (staged_) {
      for (const Item& a : items_)
        if (a.written) copy(a.host, base_ + a.offset, a.bytes);
      return;
    }
    devphys::wait();
    for (std::size_t i = 0; i < mirrors_.size(); ++i) written_[i] ? mirrors_[i].out() : mirrors_[i].done();
  }

 private:
  struct Item {
    void* host;
    std::size_t bytes, offset;
    bool written;
    std::function<void(char*)> bind;
  };
  template <class P, class T>
  void add(const char* name, P*& p, T* host, const bool written) {
    if (!staged_) {
      mirrors_.push_back(devphys::mirror(r_, name, int(mirrors_.size())));
      written_.push_back(written);
      p = mirrors_.back().ptr<T>();
      return;
    }
    const std::size_t bytes = r_.get(name).size_bytes();
    items_.push_back({host, bytes, bytes_, written, [&p](char* d) { p = reinterpret_cast<P*>(d); }});
    bytes_ += (bytes + 255) / 256 * 256;
  }
  static void copy(void* to, const void* from, const std::size_t bytes) {
    if (bytes == 0) return;
    devarena::cuda_check(cudaMemcpyAsync(to, from, bytes, cudaMemcpyDefault, Kokkos::DefaultExecutionSpace().cuda_stream()),
                         "mphys argument copy");
  }
  kcap::Record& r_;
  bool staged_;
  std::vector<Item> items_;
  std::size_t bytes_ = 0;
  char* base_ = nullptr;
  std::vector<devphys::Mirror> mirrors_;
  std::vector<bool> written_;
};

// Runs the columns on the device; false when this call needs the host code: diagnostic output fields, process-rate
// diagnostics, random parameters, or an option the host code refuses (mdev_host::device_options_ok, generated with the device copy
// from the refusals' conditions: tools/gen_mphys_device.py stops when a refusal has none).
bool run_device(kcap::Record& r, const bool constants_due) {
  using mphys_dev::MphysDevice;
  using namespace mphys_diags_mod;
  if (!mdev_host::device_options_ok()) return false;
  if (murk_inputs_mod::l_murk_advect && r.get("murk_data").count() <= 1) return false;
  if (constants_due || l_praut_diag || l_pracw_diag || l_piacw_diag || l_psacw_diag) return false;
  for (const char* d : {"superc_liq_data", "superc_rain_data", "sfwater_data", "sfrain_data", "sfsnow_data",
                        "refl_tot_data", "refl_1km_data"})
    if (r.get(d).count() > 1) return false;
  const int32_t seg_len = r.i4s("ncell_2d_no_halos");
  if (seg_len < 1) return true;
  static DeviceTiming timing;
  static const bool staged = [] { const char* e = std::getenv("LFRIC_MPHYS_STAGE"); return !(e && e[0] == '0'); }();
  timing.start(seg_len);

  MphysDevice f;
  f.nlayers = r.i4s("nlayers_mr_n");
  f.ndf_wth = r.i4s("ndf_wtheta");
  f.undf_wth = r.i4s("undf_wtheta");
  f.ndf_w3 = r.i4s("ndf_w3");
  f.undf_w3 = r.i4s("undf_w3");
  f.ndf_orog = r.i4s("ndf_ads1_sd_orog");
  f.undf_orog = r.i4s("undf_ads1_sd_orog");
  f.ndf_farr = r.i4s("ndf_ads2_f_arr");
  f.undf_farr = r.i4s("undf_ads2_f_arr");
  // (the process rates autoconv, accretion, rim_cry and rim_agg are written only with their diagnostics, which run on the host)
  DeviceArrays arrays(r, staged);
  arrays.in("mr_n_data", f.mv);
  arrays.in("mr_n_1_data", f.ml);
  arrays.in("mr_n_2_data", f.ms);
  arrays.in("mr_n_3_data", f.mr);
  arrays.in("mr_n_4_data", f.mg);
  arrays.in("bcf_in_data", f.cf);
  arrays.in("cfl_in_data", f.cfl);
  arrays.in("cff_in_data", f.cff);
  arrays.in("u_in_w3_data", f.u);
  arrays.in("v_in_w3_data", f.v);
  arrays.in("theta_data", f.theta);
  arrays.in("exner_in_wth_data", f.exner);
  arrays.in("wetrho_in_w3_data", f.wetrho);
  arrays.in("dry_rho_in_w3_data", f.dryrho);
  arrays.in("height_w3_data", f.hw3);
  arrays.in("height_wth_data", f.hwth);
  arrays.in("cloud_drop_no_conc_data", f.cdnc);
  arrays.in("sd_orog_data", f.sd_orog);
  arrays.in("f_arr_data", f.f_arr);
  arrays.in("tnuc_data", f.tnuc);
  arrays.in("map_wtheta", f.map_wth);
  arrays.in("map_w3", f.map_w3);
  arrays.in("map_ads1_sd_orog", f.map_orog);
  arrays.in("map_ads2_f_arr", f.map_farr);
  arrays.inout("dmr_mphys_data", f.dmv);
  arrays.inout("dmr_mphys_1_data", f.dml);
  arrays.inout("dmr_mphys_2_data", f.dms);
  arrays.inout("dmr_mphys_3_data", f.dmr);
  arrays.inout("dmr_mphys_4_data", f.dmg);
  arrays.inout("ls_rain_data", f.ls_rain);
  arrays.inout("ls_snow_data", f.ls_snow);
  arrays.inout("ls_graup_data", f.ls_graup);
  arrays.inout("lsca_2d_data", f.lsca);
  arrays.inout("precfrac_data", f.precfrac);
  arrays.inout("ls_rain_3d_data", f.ls_rain3d);
  arrays.inout("ls_snow_3d_data", f.ls_snow3d);
  arrays.inout("dtheta_mphys_data", f.dtheta);
  arrays.inout("dcfl_mphys_data", f.dcfl);
  arrays.inout("dcff_mphys_data", f.dcff);
  arrays.inout("dbcf_mphys_data", f.dbcf);
  // murk and conv_ppn_frac are the empty field (one element) unless used
  f.murk = nullptr;
  f.conv_ppn_frac = nullptr;
  if (r.get("murk_data").count() > 1) arrays.inout("murk_data", f.murk);
  if (r.get("conv_ppn_frac_data").count() > 1) arrays.inout("conv_ppn_frac_data", f.conv_ppn_frac);
  arrays.upload();
  timing.mark(DeviceTiming::upload, true);

  mdev::upload(Kokkos::DefaultExecutionSpace().cuda_stream(), jules_hydrology_l_var_rainfrac);
  // The columns run in chunks (whole warps) so that the interleaved arena stays a modest buffer.
  const std::size_t words = mdev::column_words(f.nlayers);
  const std::size_t fit = (std::size_t(256) << 20) / (words * 8) / devarena::column_lanes * devarena::column_lanes;
  const int chunk = int(std::max<std::size_t>(devarena::column_lanes, std::min<std::size_t>(8192, fit)));
  static devarena::DeviceBuffer arena_buffer;
  void* arena = arena_buffer.get(devarena::interleaved_bytes(std::min(chunk, int(seg_len)), words));
  const bool want_peak = std::getenv("LFRIC_MDEV_PEAK") != nullptr;  // (it waits for each chunk)
  std::size_t peak = 0;
  for (int first = 0; first < seg_len; first += chunk) {
    f.first = first;
    const int columns = std::min(chunk, seg_len - first);
    devarena::column_launch_interleaved(f, columns, arena, words);
    if (want_peak) peak = std::max(peak, devarena::interleaved_peak(arena, columns, words));
  }
  timing.mark(DeviceTiming::launch, false);
  timing.mark(DeviceTiming::kernel, true);
  if (want_peak)  // the highest arena use of any column (to check column_words)
    std::fprintf(stderr, "mphys device: arena peak %zu of %zu words, %d columns\n", peak, words, int(seg_len));

  arrays.copy_back();
  devphys::wait();
  timing.mark(DeviceTiming::copy_back, false);
  timing.stop();
  return true;
}

}  // namespace
#endif  // KOKKOS_ENABLE_CUDA

namespace {

// Larger chunks than the default: the precipitation routines allocate their work arrays per level on every call,
// which costs more with small chunks (glob-gal10, 1 thread: 3.7 s with 32 columns, 2.0 s with 144, 1.5 s unchunked).
constexpr int mphys_chunk_size = 128;

void run(kcap::Record& r, const kcap::Context& ctx) {
  const lfric::NamelistFile& nml = ctx.config;
  static bool initialised = false;
  const int32_t seg_len = r.i4s("ncell_2d_no_halos");
  if (!initialised) {
    planet_constants_mod::init(nml);
    extrusion_config_mod::init_planet_radius(nml);
    timestep_mod::init(nml);
    mphys_inputs_mod::init_precip(nml);
    mphys_bypass_mod::init(nml);
    cloud_inputs_mod::init_precip_cloud(nml);
    fsd_parameters_mod::init(nml);
    rad_input_mod::init(nml);
    mphys_diags_mod::init(nml);
    initialised = true;
  }
  cderived_mod::init(nml, r.i4s("undf_wtheta"));
  murk_inputs_mod::init(nml);
  tuning_segments_mod::init_precip_segment_size(nml, seg_len);
  jules_hydrology_l_var_rainfrac = nml.get_logical("jules_hydrology", "l_var_rainfrac", false);

  // The optional diagnostic fields are the empty field (one element) unless a diagnostic is requested.
  auto opt = [&](const char* name) -> double* {
    kcap::Array& a = r.get(name);
    return a.count() > 1 ? r.r8(name) : nullptr;
  };
  // ls_ppn sets the microphysics constants on its first call (lspcon and lsprec_set_reals write module state).
  // They are set here instead, before the chunks of columns run in parallel; ls_ppn then finds them set.
  const auto mp_const_due = [] {
    using namespace stochastic_physics_run_mod;
    return mphys_constants_mod::l_calc_mp_const || m_ci_rp[rp_idx - 1] != mphys_constants_mod::m_ci_sav ||
           (l_rp2 && i_rp_scheme == i_rp2b && mphys_inputs_mod::x1r != x1r_rp[rp_idx - 1]);
  };
  if (mp_const_due()) {
    lspcon();
    lsprec_mod::lsprec_set_reals();
  }
#ifdef KOKKOS_ENABLE_CUDA
  // Opt-in (LFRIC_MPHYS_DEVICE=1): the first version was 13 times slower than the host at 8 threads on a C12 grid (864 columns, one
  // per thread; JOURNAL 2026-12-21). The storage and the transfers have been rewritten since (JOURNAL 2026-12-22) and not been
  // built, tested or timed, so the host stays the default.
  static const bool want_device = [] { const char* e = std::getenv("LFRIC_MPHYS_DEVICE"); return e && e[0] == '1'; }();
  if (want_device && devphys::enabled() && run_device(r, mp_const_due())) return;
  if (std::getenv("LFRIC_MDEV_PEAK")) std::fprintf(stderr, "mphys device: host fallback (enabled=%d)\n", int(devphys::enabled()));
#endif
  // The columns are independent, so the chunks of columns run in parallel (support/column_chunks.hpp); the
  // Fortran threads the column loops and the ls_ppnc segments inside instead. (With random parameters ls_ppn
  // would set the constants on every call: then there is one chunk.)
  for_column_chunks("mphys_chunks", seg_len, [&](const int first, const int n) {
    mphys_code(r.i4s("nlayers_mr_n"), n, r.r8("mr_n_data"), r.r8("mr_n_1_data"), r.r8("mr_n_2_data"),
               r.r8("mr_n_3_data"), r.r8("mr_n_4_data"), r.r8("bcf_in_data"), r.r8("cfl_in_data"), r.r8("cff_in_data"),
               r.r8("u_in_w3_data"), r.r8("v_in_w3_data"), r.r8("theta_data"), r.r8("exner_in_wth_data"),
               r.r8("wetrho_in_w3_data"), r.r8("dry_rho_in_w3_data"), r.r8("height_w3_data"), r.r8("height_wth_data"),
               r.r8("cloud_drop_no_conc_data"), opt("murk_data"), r.r8("sd_orog_data"), r.r8("dmr_mphys_data"),
               r.r8("dmr_mphys_1_data"), r.r8("dmr_mphys_2_data"), r.r8("dmr_mphys_3_data"), r.r8("dmr_mphys_4_data"),
               r.r8("ls_rain_data"), r.r8("ls_snow_data"), r.r8("ls_graup_data"), r.r8("lsca_2d_data"),
               r.r8("precfrac_data"), r.r8("ls_rain_3d_data"), r.r8("ls_snow_3d_data"), r.r8("autoconv_data"),
               r.r8("accretion_data"), r.r8("rim_cry_data"), r.r8("rim_agg_data"), r.r8("dtheta_mphys_data"),
               r.r8("dcfl_mphys_data"), r.r8("dcff_mphys_data"), r.r8("dbcf_mphys_data"), r.r8("f_arr_data"),
               r.r8("tnuc_data"), opt("superc_liq_data"), opt("superc_rain_data"), opt("sfwater_data"),
               opt("sfrain_data"), opt("sfsnow_data"), opt("refl_tot_data"), opt("refl_1km_data"),
               opt("conv_ppn_frac_data"), r.i4s("ndf_wtheta"), r.i4s("undf_wtheta"), r.i4("map_wtheta") + first * r.i4s("ndf_wtheta"),
               r.i4s("ndf_w3"), r.i4s("undf_w3"), r.i4("map_w3") + first * r.i4s("ndf_w3"), r.i4s("ndf_ads1_sd_orog"),
               r.i4s("undf_ads1_sd_orog"), r.i4("map_ads1_sd_orog") + first * r.i4s("ndf_ads1_sd_orog"), r.i4s("ndf_ads2_f_arr"), r.i4s("undf_ads2_f_arr"),
               r.i4("map_ads2_f_arr") + first * r.i4s("ndf_ads2_f_arr"));
  }, mp_const_due() ? seg_len : mphys_chunk_size);
}

}  // namespace

LFRIC_KCAP_KERNEL("mphys", run);
LFRIC_KCAP_DEVICE_KERNEL("mphys");

}  // namespace lfric::physics
