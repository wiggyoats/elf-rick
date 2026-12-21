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
      *autoconv, *accretion, *rim_cry, *rim_agg, *dtheta, *dcfl, *dcff, *dbcf;
  const double *f_arr, *tnuc;
  double* conv_ppn_frac;
  const int32_t *map_wth, *map_w3, *map_orog, *map_farr;
  KOKKOS_INLINE_FUNCTION void operator()(const int c) const {
    const int32_t col = first + c;
    mdev::mphys_code(nlayers, 1, mv, ml, ms, mr, mg, cf, cfl, cff, u, v, theta, exner, wetrho, dryrho, hw3, hwth, cdnc,
                     murk, sd_orog, dmv, dml, dms, dmr, dmg, ls_rain, ls_snow, ls_graup, lsca, precfrac, ls_rain3d,
                     ls_snow3d, autoconv, accretion, rim_cry, rim_agg, dtheta, dcfl, dcff, dbcf, f_arr, tnuc, nullptr,
                     nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, conv_ppn_frac, ndf_wth, undf_wth,
                     map_wth + std::size_t(col) * ndf_wth, ndf_w3, undf_w3, map_w3 + std::size_t(col) * ndf_w3, ndf_orog,
                     undf_orog, map_orog + std::size_t(col) * ndf_orog, ndf_farr, undf_farr,
                     map_farr + std::size_t(col) * ndf_farr);
  }
};

}  // namespace mphys_dev

namespace {

// Bytes of arena per column thread: mphys_code keeps about 40 work arrays of nlayers doubles, the precipitation routines
// a few hundred one-element vectors.
std::size_t mphys_arena_bytes(const int nlayers) { return std::size_t(400) * nlayers + 24576; }

// Runs the columns on the device; false when this call needs the host code (diagnostic output fields, process-rate
// diagnostics or random parameters, which the device copy does not do).
bool run_device(kcap::Record& r, const bool constants_due) {
  using mphys_dev::MphysDevice;
  using namespace mphys_diags_mod;
  if (constants_due || mphys_inputs_mod::l_orograin || l_praut_diag || l_pracw_diag || l_piacw_diag || l_psacw_diag) return false;
  for (const char* d : {"superc_liq_data", "superc_rain_data", "sfwater_data", "sfrain_data", "sfsnow_data",
                        "refl_tot_data", "refl_1km_data"})
    if (r.get(d).count() > 1) return false;
  const int32_t seg_len = r.i4s("ncell_2d_no_halos");
  if (seg_len < 1) return true;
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
  int slot = 0;
  const auto in = [&](const char* name) { return devphys::mirror(r, name, slot++); };
  const auto mv = in("mr_n_data"), ml = in("mr_n_1_data"), ms = in("mr_n_2_data"), mr = in("mr_n_3_data"),
             mg = in("mr_n_4_data"), cf = in("bcf_in_data"), cfl = in("cfl_in_data"), cff = in("cff_in_data"),
             u = in("u_in_w3_data"), v = in("v_in_w3_data"), theta = in("theta_data"),
             exner = in("exner_in_wth_data"), wetrho = in("wetrho_in_w3_data"), dryrho = in("dry_rho_in_w3_data"),
             hw3 = in("height_w3_data"), hwth = in("height_wth_data"), cdnc = in("cloud_drop_no_conc_data"),
             sd_orog = in("sd_orog_data"), dmv = in("dmr_mphys_data"), dml = in("dmr_mphys_1_data"),
             dms = in("dmr_mphys_2_data"), dmr = in("dmr_mphys_3_data"), dmg = in("dmr_mphys_4_data"),
             ls_rain = in("ls_rain_data"), ls_snow = in("ls_snow_data"), ls_graup = in("ls_graup_data"),
             lsca = in("lsca_2d_data"), precfrac = in("precfrac_data"), ls_rain3d = in("ls_rain_3d_data"),
             ls_snow3d = in("ls_snow_3d_data"), autoconv = in("autoconv_data"), accretion = in("accretion_data"),
             rim_cry = in("rim_cry_data"), rim_agg = in("rim_agg_data"), dtheta = in("dtheta_mphys_data"),
             dcfl = in("dcfl_mphys_data"), dcff = in("dcff_mphys_data"), dbcf = in("dbcf_mphys_data"),
             f_arr = in("f_arr_data"), tnuc = in("tnuc_data"), map_wth = in("map_wtheta"), map_w3 = in("map_w3"),
             map_orog = in("map_ads1_sd_orog"), map_farr = in("map_ads2_f_arr");
  // murk and conv_ppn_frac are the empty field (one element) unless used
  const bool have_murk = r.get("murk_data").count() > 1, have_cpf = r.get("conv_ppn_frac_data").count() > 1;
  devphys::Mirror murk, cpf;
  if (have_murk) murk = in("murk_data");
  if (have_cpf) cpf = in("conv_ppn_frac_data");
  f.mv = mv.ptr<double>(); f.ml = ml.ptr<double>(); f.ms = ms.ptr<double>(); f.mr = mr.ptr<double>();
  f.mg = mg.ptr<double>(); f.cf = cf.ptr<double>(); f.cfl = cfl.ptr<double>(); f.cff = cff.ptr<double>();
  f.u = u.ptr<double>(); f.v = v.ptr<double>(); f.theta = theta.ptr<double>(); f.exner = exner.ptr<double>();
  f.wetrho = wetrho.ptr<double>(); f.dryrho = dryrho.ptr<double>(); f.hw3 = hw3.ptr<double>();
  f.hwth = hwth.ptr<double>(); f.cdnc = cdnc.ptr<double>(); f.sd_orog = sd_orog.ptr<double>();
  f.murk = have_murk ? murk.ptr<double>() : nullptr;
  f.dmv = dmv.ptr<double>(); f.dml = dml.ptr<double>(); f.dms = dms.ptr<double>(); f.dmr = dmr.ptr<double>();
  f.dmg = dmg.ptr<double>(); f.ls_rain = ls_rain.ptr<double>(); f.ls_snow = ls_snow.ptr<double>();
  f.ls_graup = ls_graup.ptr<double>(); f.lsca = lsca.ptr<double>(); f.precfrac = precfrac.ptr<double>();
  f.ls_rain3d = ls_rain3d.ptr<double>(); f.ls_snow3d = ls_snow3d.ptr<double>(); f.autoconv = autoconv.ptr<double>();
  f.accretion = accretion.ptr<double>(); f.rim_cry = rim_cry.ptr<double>(); f.rim_agg = rim_agg.ptr<double>();
  f.dtheta = dtheta.ptr<double>(); f.dcfl = dcfl.ptr<double>(); f.dcff = dcff.ptr<double>(); f.dbcf = dbcf.ptr<double>();
  f.f_arr = f_arr.ptr<double>(); f.tnuc = tnuc.ptr<double>();
  f.conv_ppn_frac = have_cpf ? cpf.ptr<double>() : nullptr;
  f.map_wth = map_wth.ptr<int32_t>(); f.map_w3 = map_w3.ptr<int32_t>(); f.map_orog = map_orog.ptr<int32_t>();
  f.map_farr = map_farr.ptr<int32_t>();

  const auto t_launch = std::chrono::steady_clock::now();
  cudaStream_t stream = Kokkos::DefaultExecutionSpace().cuda_stream();
  mdev::upload(stream);
  cudaMemcpyToSymbolAsync(mdev::jules_hydrology_l_var_rainfrac, &jules_hydrology_l_var_rainfrac, sizeof(bool), 0,
                          cudaMemcpyHostToDevice, stream);
  // The columns run in chunks so that the per-thread arenas stay a modest managed buffer.
  const std::size_t slice = mphys_arena_bytes(f.nlayers);
  const int chunk = int(std::max<std::size_t>(64, std::min<std::size_t>(4096, (std::size_t(96) << 20) / slice)));
  void* arena = devphys::scratch(slot, std::size_t(std::min(chunk, int(seg_len))) * slice);
  for (int first = 0; first < seg_len; first += chunk) {
    f.first = first;
    devarena::column_launch(f, std::min(chunk, seg_len - first), arena, slice);
  }
  devphys::wait();
  if (std::getenv("LFRIC_MDEV_PEAK")) {  // the highest arena use of any column (to size mphys_arena_bytes)
    std::size_t peak = 0;
    for (int c = 0; c < std::min(chunk, int(seg_len)); ++c)
      peak = std::max(peak, reinterpret_cast<const std::size_t*>(static_cast<const char*>(arena) + std::size_t(c) * slice)[2]);
    std::fprintf(stderr, "mphys device: arena peak %zu of %zu bytes, %d columns, launch+kernel %.3f s\n", peak, slice, int(seg_len),
                 std::chrono::duration<double>(std::chrono::steady_clock::now() - t_launch).count());
  }
  for (const auto* m : {&dmv, &dml, &dms, &dmr, &dmg, &ls_rain, &ls_snow, &ls_graup, &lsca, &precfrac, &ls_rain3d,
                        &ls_snow3d, &autoconv, &accretion, &rim_cry, &rim_agg, &dtheta, &dcfl, &dcff, &dbcf})
    m->out();
  if (have_murk) murk.out();
  if (have_cpf) cpf.out();
  for (const auto* m : {&mv, &ml, &ms, &mr, &mg, &cf, &cfl, &cff, &u, &v, &theta, &exner, &wetrho, &dryrho, &hw3, &hwth,
                        &cdnc, &sd_orog, &f_arr, &tnuc})
    m->done();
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
  // Opt-in (LFRIC_MPHYS_DEVICE=1): bit for bit, but on a C12 grid (864 columns, one per thread) the device is about 13 times
  // slower than the host at 8 threads (JOURNAL 2026-12-21), so the host stays the default.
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
