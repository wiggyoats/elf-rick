// lsp_ice (UM large_scale_precipitation/lsp_ice-lspice3d.f90).
// Ported: the UM mixed-phase scheme as LFRic runs it for the BOMEX case: one ice prognostic (no
// l_crystals, no l_mcr_qcf2), prognostic rain, no graupel, no prognostic precipitation fraction,
// sedimentation at the start (sediment_loc = all_sed_start), the seeder-feeder orographic scheme
// (l_orograin, l_orogrime), no water tracers, no reflectivity diagnostics.
#include "support/scratch_alloc.hpp"
#include "science/physics_schemes/um/lsp_ice-lspice3d.hpp"
#include "science/physics_schemes/um/mphys_reflec.hpp"

#include <memory>
#include <stdexcept>
#include <vector>

#include "support/fortran32.hpp"
#include "science/physics_schemes/um/lsp_accretion.hpp"
#include "science/physics_schemes/um/lsp_autoc.hpp"
#include "science/physics_schemes/um/lsp_capture.hpp"
#include "science/physics_schemes/um/lsp_combine_precfrac.hpp"
#include "science/physics_schemes/um/lsp_deposition.hpp"
#include "science/physics_schemes/um/lsp_evap.hpp"
#include "science/physics_schemes/um/lsp_evap_snow.hpp"
#include "science/physics_schemes/um/lsp_fall.hpp"
#include "science/physics_schemes/um/lsp_fall_precfrac.hpp"
#include "science/physics_schemes/um/lsp_graup_autoc.hpp"
#include "science/physics_schemes/um/lsp_init.hpp"
#include "science/physics_schemes/um/lsp_melting.hpp"
#include "science/physics_schemes/um/lsp_nucleation.hpp"
#include "science/physics_schemes/um/lsp_orogwater.hpp"
#include "science/physics_schemes/um/lsp_riming.hpp"
#include "science/physics_schemes/um/lsp_settle.hpp"
#include "science/physics_schemes/um/lsp_subgrid.hpp"
#include "science/physics_schemes/um/lsp_tidy.hpp"
#include "science/physics_schemes/um/lsp_update_precfrac.hpp"
#include "science/physics_schemes/um/modules/gen_phys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/lsprec_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_bypass_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/science_fixes_mod.hpp"

namespace lfric::physics {

using namespace lsprec_mod;

// lsp_ice
void lsp_ice(LspIceArgs& a) {
  using mphys_inputs_mod::all_sed_start;
  using mphys_inputs_mod::gr_field_psd;
  using mphys_inputs_mod::gr_srcols;
  using mphys_inputs_mod::graupel_option;
  using mphys_inputs_mod::i_homog_areas;
  using mphys_inputs_mod::i_sg_correl;
  using mphys_inputs_mod::i_update_precfrac;
  using mphys_inputs_mod::l_subgrid_graupel_frac;
  using mphys_inputs_mod::i_mcr_iter;
  using mphys_inputs_mod::i_mcr_iter_none;
  using mphys_inputs_mod::l_mcr_precfrac;
  using mphys_inputs_mod::l_mcr_qcf2;
  using mphys_inputs_mod::l_mcr_qgraup;
  using mphys_inputs_mod::l_mcr_qrain;
  using mphys_inputs_mod::l_orograin;
  using mphys_inputs_mod::l_orogrime;
  using mphys_inputs_mod::l_proc_fluxes;
  using mphys_inputs_mod::l_psd;
  using mphys_inputs_mod::not_generic_size_dist;
  using mphys_inputs_mod::l_shape_rime;
  using mphys_inputs_mod::sediment_loc;
  const int points = a.points;
  const bool l_crystals = mphys_bypass_mod::l_crystals;

  if (l_crystals) throw std::runtime_error("lsp_ice: l_crystals not ported");
  if (l_mcr_qcf2) throw std::runtime_error("lsp_ice: l_mcr_qcf2 not ported");
  if (l_mcr_qgraup && graupel_option != gr_srcols)
    throw std::runtime_error("lsp_ice: graupel_option /= gr_srcols not ported");
  if (!l_mcr_qrain) throw std::runtime_error("lsp_ice: .not. l_mcr_qrain not ported");
  if (sediment_loc != all_sed_start) throw std::runtime_error("lsp_ice: sediment_loc /= all_sed_start not ported");
  if (!l_shape_rime) throw std::runtime_error("lsp_ice: .not. l_shape_rime not ported");
  if (!science_fixes_mod::l_fix_mcr_frac_ice) throw std::runtime_error("lsp_ice: .not. l_fix_mcr_frac_ice not ported");
  if (!gen_phys_inputs_mod::l_mr_physics) throw std::runtime_error("lsp_ice: .not. l_mr_physics not ported");

  // locals (real_lsprec)
  auto V = [&](svec<float>& v) { v.assign(points, 0.0f); return v.data(); };
  svec<float> v_qs, v_qsl, v_snowt_agg, v_snowt_cry, v_rainratet, v_graupratet, v_ql_orog, v_cf_orog,
      v_ql_orog1, v_t1a, v_t1b, v_qrain1a, v_qrain1b, v_qsnow1a, v_qsnow1b, v_pracw1a, v_pracw1b, v_psacw1a,
      v_psacw1b, v_dqrain, v_dqsnow, v_rain_liq_orog, v_rain_mix_orog, v_area_mix_orog, v_area_liq_orog, v_altitude,
      v_rho, v_rhor, v_esi, v_esw, v_cfice, v_cficei, v_rainfraci, v_cfliq, v_cf, v_dhi, v_dhir, v_corr, v_rocor,
      v_corr2, v_tcg, v_tcgi, v_tcgc, v_tcgci, v_tcgg, v_tcggi, v_area_liq, v_area_mix, v_area_ice, v_area_clear,
      v_areamix_over_cfliq, v_rain_liq, v_rain_mix, v_rain_ice, v_rain_clear, v_q_ice, v_q_clear, v_qcf_agg,
      v_qcf_cry, v_qcf_tot, v_frac_ice_fall, v_lheat_correc_liq, v_lheat_correc_ice, v_q_ice_1, v_q_ice_2,
      v_area_ice_1, v_area_ice_2, v_qcft, v_cf_transfer_diag, v_cfl_transfer_diag, v_cff_transfer_diag,
      v_rf_transfer_diag, v_graut_psdep, v_graut_psacw, v_psacw_prev, v_dummy, v_dqprec_liq, v_dqprec_mix,
      v_dqprec_ice, v_dqprec_clear, v_rain_new, v_dqprec_new, v_cry_nofall, v_agg_nofall, v_rain_nofall,
      v_graup_nofall, v_qprec;
  float *qs = V(v_qs), *qsl = V(v_qsl), *snowt_agg = V(v_snowt_agg), *snowt_cry = V(v_snowt_cry),
        *rainratet = V(v_rainratet), *graupratet = V(v_graupratet), *ql_orog = V(v_ql_orog),
        *cf_orog = V(v_cf_orog), *ql_orog1 = V(v_ql_orog1), *t1a = V(v_t1a), *t1b = V(v_t1b),
        *qrain1a = V(v_qrain1a), *qrain1b = V(v_qrain1b), *qsnow1a = V(v_qsnow1a), *qsnow1b = V(v_qsnow1b),
        *pracw1a = V(v_pracw1a), *pracw1b = V(v_pracw1b), *psacw1a = V(v_psacw1a), *psacw1b = V(v_psacw1b),
        *dqrain = V(v_dqrain), *dqsnow = V(v_dqsnow), *rain_liq_orog = V(v_rain_liq_orog),
        *rain_mix_orog = V(v_rain_mix_orog), *area_mix_orog = V(v_area_mix_orog),
        *area_liq_orog = V(v_area_liq_orog), *rho = V(v_rho), *rhor = V(v_rhor), *esi = V(v_esi),
        *esw = V(v_esw), *cfice = V(v_cfice), *cficei = V(v_cficei), *rainfraci = V(v_rainfraci),
        *cfliq = V(v_cfliq), *cf = V(v_cf), *dhi = V(v_dhi), *dhir = V(v_dhir), *corr = V(v_corr),
        *rocor = V(v_rocor), *corr2 = V(v_corr2), *tcg = V(v_tcg), *tcgi = V(v_tcgi), *tcgc = V(v_tcgc),
        *tcgci = V(v_tcgci), *tcgg = V(v_tcgg), *tcggi = V(v_tcggi), *area_liq = V(v_area_liq),
        *area_mix = V(v_area_mix), *area_ice = V(v_area_ice), *area_clear = V(v_area_clear),
        *areamix_over_cfliq = V(v_areamix_over_cfliq), *rain_liq = V(v_rain_liq), *rain_mix = V(v_rain_mix),
        *rain_ice = V(v_rain_ice), *rain_clear = V(v_rain_clear), *q_ice = V(v_q_ice), *q_clear = V(v_q_clear),
        *qcf_agg = V(v_qcf_agg), *qcf_cry = V(v_qcf_cry), *qcf_tot = V(v_qcf_tot),
        *frac_ice_fall = V(v_frac_ice_fall), *lheat_correc_liq = V(v_lheat_correc_liq),
        *lheat_correc_ice = V(v_lheat_correc_ice), *q_ice_1 = V(v_q_ice_1), *q_ice_2 = V(v_q_ice_2),
        *area_ice_1 = V(v_area_ice_1), *area_ice_2 = V(v_area_ice_2), *qcft = V(v_qcft),
        *cf_transfer_diag = V(v_cf_transfer_diag), *cfl_transfer_diag = V(v_cfl_transfer_diag),
        *cff_transfer_diag = V(v_cff_transfer_diag), *rf_transfer_diag = V(v_rf_transfer_diag),
        *graut_psdep = V(v_graut_psdep), *graut_psacw = V(v_graut_psacw), *psacw_prev = V(v_psacw_prev),
        *dummy = V(v_dummy), *dqprec_liq = V(v_dqprec_liq), *dqprec_mix = V(v_dqprec_mix),
        *dqprec_ice = V(v_dqprec_ice), *dqprec_clear = V(v_dqprec_clear), *rain_new = V(v_rain_new),
        *dqprec_new = V(v_dqprec_new), *cry_nofall = V(v_cry_nofall), *agg_nofall = V(v_agg_nofall),
        *rain_nofall = V(v_rain_nofall), *graup_nofall = V(v_graup_nofall), *qprec = V(v_qprec);
  std::unique_ptr<bool[]> l_use_agg_vt(new bool[points]()), l_enh_rime(new bool[points]());
  (void)dummy; (void)rainfraci; (void)dqprec_liq; (void)dqprec_mix; (void)dqprec_ice; (void)dqprec_clear;
  (void)tcgc; (void)tcgci;
  (void)qcf_tot; (void)a.tnuc_new;

  const float lsrcp = lcrcp + lfrcp;

  lsp_init(points, timestep, timestep_mp, a.t, a.p, a.cttemp, a.deltaz, a.rhodz_dry, a.rhodz_moist, rho, rhor, dhi,
           dhir, a.qcf, a.qcf2, a.qrain, a.qgraup, a.rainrate, qcf_agg, qcf_cry, qcf_tot, a.frac_agg, qs, qsl, esi, esw,
           cf_transfer_diag, cfl_transfer_diag, cff_transfer_diag, rf_transfer_diag, a.snow_cry, a.snow_agg, snowt_cry,
           snowt_agg, rainratet, graupratet, lheat_correc_liq, lheat_correc_ice, corr, corr2, rocor, agg_nofall,
           cry_nofall, rain_nofall, graup_nofall, tcg, tcgi, tcgc, tcgci, tcgg, tcggi, a.cficekeep, a.vm_cry, a.vm_agg,
           l_use_agg_vt.get(), a.vm_used, graut_psdep, graut_psacw, psacw_prev, a.rainfrac, a.precfrac_k);

  const float one_over_tsi = one / (timestep_mp * a.niters_mp);

  for (int i = 1; i <= points; ++i) {
    const int j = i - 1;
    if (l_use_agg_vt[j]) {
      a.vtbranch_flag[j] = one;
    } else {
      a.vtbranch_flag[j] = zero;
    }
    cfice[j] = fmax2(a.cficekeep[j], 0.001f);
    cficei[j] = one / cfice[j];
    cf[j] = a.cfkeep[j];
    cfliq[j] = a.cfliqkeep[j];
    cf[j] = fmin2(fmax2(cf[j], cfice[j]), (cfice[j] + cfliq[j]));
    area_ice[j] = fmax2(cf[j] - cfliq[j], zero);
    area_clear[j] = fmax2(one - cf[j], zero);
    if (a.snow_cry[j] + a.snow_agg[j] <= zero) {
      a.cttemp[j] = a.t[j];
    }
  }

  // l_fix_mcr_frac_ice
  for (int i = 1; i <= points; ++i) {
    const int j = i - 1;
    if (qcf_agg[j] > zero || qcf_cry[j] > zero || a.snow_agg[j] > zero || a.snow_cry[j] > zero) {
      a.cficekeep[j] = cfice[j];
      a.cfkeep[j] = cf[j];
    }
  }

  // sediment_loc == all_sed_start: settling of droplets, then sedimentation of ice and rain
  lsp_settle(points, one_over_tsi, a.q, a.qcl, a.t, a.droplet_flux, a.bland, cfliq, rho, rhor, corr2, lcrcp, dhi, dhir,
             a.n_drop_tpr, a.plset, a.plevpset);

  if (l_mcr_precfrac) {
    lsp_fall_precfrac(points, a.qrain, a.qgraup, a.rainrate, a.grauprate, dhi, rhor, a.precfrac_k,
                      a.precfrac_fall);
  }

  lsp_fall(points, qcf_cry, qcf_agg, a.frac_agg, a.qrain, a.qgraup, a.t, a.snow_agg, a.snow_cry, a.rainrate,
           a.grauprate, snowt_agg, snowt_cry, rainratet, graupratet, a.vf_agg, a.vf_cry, a.vf_rain, a.vf_graup,
           area_clear, area_ice, cfice, cficei, a.frac_ice_above, frac_ice_fall, a.cfkeep, a.cfliqkeep, a.cficekeep, rho,
           rhor, tcgi, tcgci, corr, dhi, dhir, a.rainfrac, a.pifall, a.psfall, a.prfall, a.pgfall, one_over_tsi,
           cf_transfer_diag, cff_transfer_diag, a.uk, a.vk, a.ukp1, a.vkp1, a.r_theta_levels_c,
           a.fv_cos_theta_latitude_c, l_use_agg_vt.get(), a.vm_used);

  if (l_proc_fluxes) {
    float tmp;
    for (int i = 1; i <= points; ++i) {
      const int j = i - 1;
      tmp = snowt_cry[j] * dhi[j] * rhor[j];
      if (tmp > zero) {
        cry_nofall[j] = qcf_cry[j] / (qcf_cry[j] + tmp);
        qcf_cry[j] = qcf_cry[j] + tmp;
      }
    }
    for (int i = 1; i <= points; ++i) {
      const int j = i - 1;
      tmp = snowt_agg[j] * dhi[j] * rhor[j];
      if (tmp > zero) {
        agg_nofall[j] = qcf_agg[j] / (qcf_agg[j] + tmp);
        qcf_agg[j] = qcf_agg[j] + tmp;
      }
    }
    for (int i = 1; i <= points; ++i) {
      const int j = i - 1;
      tmp = rainratet[j] * dhi[j] * rhor[j];
      if (tmp > zero) {
        rain_nofall[j] = a.qrain[j] / (a.qrain[j] + tmp);
        a.qrain[j] = a.qrain[j] + tmp;
      }
    }
    if (l_mcr_qgraup) {
      for (int i = 1; i <= points; ++i) {
        const int j = i - 1;
        tmp = graupratet[j] * dhi[j] * rhor[j];
        if (tmp > zero) {
          graup_nofall[j] = a.qgraup[j] / (a.qgraup[j] + tmp);
          a.qgraup[j] = a.qgraup[j] + tmp;
        }
      }
    }
  }

  lsp_subgrid(points, a.q, qcf_cry, qcf_agg, qcf_tot, a.t, qsl, qs, a.snow_cry, a.snow_agg, cry_nofall, agg_nofall,
              q_ice, q_clear, q_ice_1, q_ice_2, area_liq, area_mix, area_ice, area_clear, area_ice_1, area_ice_2,
              areamix_over_cfliq, rain_liq, rain_mix, rain_ice, rain_clear, cf, cfliq, cfice, cficei, a.cfkeep,
              a.cficekeep, a.rainfrac, rainfraci, a.precfrac_k, rain_new, dqprec_liq, dqprec_mix, dqprec_ice,
              dqprec_clear, dqprec_new, lsrcp, a.rhcpt);

  // l_crystals = .false.
  lsp_nucleation(points, timestep, a.q, a.qcl, a.tnuc_new, a.qrain, qcf_agg, a.qgraup, a.t, qs, qsl, cfliq, area_liq,
                 area_mix, a.cfkeep, a.cfliqkeep, a.cficekeep, a.rainfrac, rain_liq, rain_mix, rain_ice, rain_clear,
                 rainfraci, rho, rhor, lheat_correc_ice, corr, dhir, rain_nofall, lfrcp, lsrcp, a.piprm, a.piprr,
                 a.pifrw, a.pifrr, one_over_tsi, cf_transfer_diag, cfl_transfer_diag, cff_transfer_diag,
                 rf_transfer_diag, dqprec_liq, dqprec_mix, dqprec_ice, dqprec_clear);

  for (int i = 1; i <= points; ++i) qcft[i - 1] = qcf_cry[i - 1] + qcf_agg[i - 1];

  lsp_deposition(points, timestep_mp, a.q, a.qcl, qcf_agg, qcft, a.t, a.p, q_ice_1, q_ice_2, area_ice_1, area_ice_2,
                 esi, qs, qsl, area_mix, cfliq, cfice, cficei, areamix_over_cfliq, a.cfkeep, a.cfliqkeep, a.cficekeep,
                 rho, tcg, tcgi, corr2, rocor, lheat_correc_ice, agg_nofall, lfrcp, lsrcp, 1, l_psd, a.psdep,
                 graut_psdep, one_over_tsi, cf_transfer_diag, cfl_transfer_diag, cff_transfer_diag,
                 l_use_agg_vt.get());

  // .not. l_mcr_qcf2 (no snow autoconversion, no collection)

  if (i_mcr_iter != i_mcr_iter_none) {
    for (int i = 1; i <= points; ++i) psacw_prev[i - 1] = a.psacw[i - 1];
  }

  // l_orograin .and. l_orogrime (off: the orographic arrays stay unset, l_enh_rime false)
  if (l_orograin && l_orogrime) {
    for (int i = 1; i <= points; ++i) {
      const int j = i - 1;
      ql_orog[j] = zero;
      cf_orog[j] = zero;
      qsnow1a[j] = zero;
      qsnow1b[j] = zero;
      psacw1a[j] = zero;
      psacw1b[j] = zero;
      t1a[j] = zero;
      t1b[j] = zero;
      area_mix_orog[j] = zero;
      area_liq_orog[j] = zero;
      dqsnow[j] = zero;
      l_enh_rime[j] = false;
    }

    lsp_orogwater(points, a.hmteff, a.zb, a.r_theta_levels_c, a.r_theta_surf_c, a.fv_cos_theta_latitude_c, a.p, a.t,
                  a.q, qsl, esw, a.qcl, ql_orog, cf_orog);

    for (int i = 1; i <= points; ++i) {
      const int j = i - 1;
      qsnow1a[j] = qcf_agg[j];
      qsnow1b[j] = qcf_agg[j];
      t1a[j] = a.t[j];
      t1b[j] = a.t[j];
      psacw1a[j] = a.psacw[j];
      psacw1b[j] = a.psacw[j];
      ql_orog1[j] = ql_orog[j];
      a.sfwater[j] = a.sfwater[j] + (ql_orog[j] / a.niters_mp);
      area_mix_orog[j] = fmax2(zero, (cf_orog[j] + cfice[j] - one));
      area_liq_orog[j] = fmax2(zero, (cf_orog[j] - area_mix_orog[j]));
    }

    lsp_riming(points, timestep_mp, a.qcl, qcf_agg, a.t, area_liq, area_mix, cfliq, cficei, rho, m0, tcg, tcgi, corr,
               agg_nofall, lfrcp, 1, l_psd, a.psacw, one_over_tsi, l_use_agg_vt.get());

    lsp_riming(points, timestep_mp, ql_orog, qsnow1b, t1b, area_liq_orog, area_mix_orog, cf_orog, cficei, rho, m0, tcg,
               tcgi, corr, agg_nofall, lfrcp, 1, l_psd, psacw1b, one_over_tsi, l_use_agg_vt.get());

    for (int i = 1; i <= points; ++i) {
      const int j = i - 1;
      dqsnow[j] = fmax2(zero, qsnow1b[j] - qsnow1a[j]);
      if (dqsnow[j] > zero && ql_orog1[j] > zero) {
        l_enh_rime[j] = true;
        qcf_agg[j] = qcf_agg[j] + dqsnow[j];
        a.q[j] = a.q[j] - dqsnow[j];
        a.t[j] = a.t[j] + (dqsnow[j] * lsrcp);
        a.psacw[j] = a.psacw[j] + (psacw1b[j] - psacw1a[j]);
        a.sfsnow[j] = a.sfsnow[j] + dqsnow[j] * one_over_tsi;
      }
    }
  }

  if (i_mcr_iter == i_mcr_iter_none) {
    for (int i = 1; i <= points; ++i) graut_psacw[i - 1] = a.psacw[i - 1];
  } else {
    for (int i = 1; i <= points; ++i) graut_psacw[i - 1] = fmax2(zero, (a.psacw[i - 1] - psacw_prev[i - 1]));
  }

  if (l_mcr_qgraup) {
    lsp_graup_autoc(points, timestep_mp, a.qrain, qcf_agg, a.qgraup, a.t, rho, graut_psacw, graut_psdep, a.pgaut,
                    agg_nofall, one_over_tsi, area_mix, area_mix_orog, l_enh_rime.get(), dqprec_mix, dqprec_ice,
                    dqprec_new, rain_mix, rain_ice, rain_new, a.precfrac_k);

    if (l_subgrid_graupel_frac) {
      lsp_riming_graupel(points, timestep_mp, one_over_tsi, a.qrain, a.qcl, a.qgraup, a.t, cfliq, rho, tcgg, tcggi,
                         corr, a.pgacw, rainfraci, rain_liq, rain_mix, graup_nofall, dqprec_liq, dqprec_mix,
                         a.precfrac_k);
    } else {
      lsp_riming_sphere(points, timestep_mp, a.qcl, a.qgraup, a.t, area_liq, area_mix, cfliq, cficei, rho, m0, tcgg,
                        tcggi, corr, graup_nofall, lfrcp, 3, not_generic_size_dist, a.pgacw, one_over_tsi,
                        l_use_agg_vt.get());
    }

    if (graupel_option == gr_field_psd || graupel_option == gr_srcols) {
      for (int i = 1; i <= points; ++i) a.pgacs[i - 1] = zero;
    }
  }

  // lsp_capture (aggregates)
  lsp_capture(points, timestep_mp, qcf_agg, a.qrain, a.qgraup, a.t, cficei, a.rainfrac, rain_liq, rain_mix, rain_ice,
              rain_clear, rho, rhor, m0, tcg, tcgi, corr, dhir, agg_nofall, rain_nofall, lfrcp, 1, l_psd, a.psacr,
              one_over_tsi, l_use_agg_vt.get(), dqprec_mix, dqprec_ice, a.precfrac_k);

  for (int i = 1; i <= points; ++i) qcft[i - 1] = qcf_cry[i - 1] + qcf_agg[i - 1];

  lsp_evap_snow(points, timestep_mp, a.q, q_ice, qcf_agg, qcft, a.t, a.p, esw, qsl, area_ice, cficei, a.cfkeep,
                a.cficekeep, rho, tcg, tcgi, corr2, rocor, agg_nofall, lheat_correc_liq, lsrcp, 1, l_psd, a.psmltevp,
                one_over_tsi, cf_transfer_diag, cff_transfer_diag, l_use_agg_vt.get());

  for (int i = 1; i <= points; ++i) qcft[i - 1] = qcf_cry[i - 1] + qcf_agg[i - 1];

  lsp_melting(points, timestep_mp, a.q, q_ice, a.qgraup, qcf_agg, qcft, a.qrain, qsl, a.t, a.p, area_liq, area_mix,
              area_ice, area_clear, cficei, a.frac_ice_above, a.rainfrac, rain_liq, rain_mix, rain_ice, rain_clear,
              rain_new, a.cfkeep, a.cficekeep, rho, rhor, m0, tcgc, tcgci, corr2, rocor, agg_nofall, lfrcp, 1, l_psd,
              a.psmlt, one_over_tsi, cf_transfer_diag, cff_transfer_diag, rf_transfer_diag, l_use_agg_vt.get(),
              dqprec_ice, dqprec_mix, dqprec_new, a.precfrac_k);

  if (l_mcr_qgraup) {
    if (l_subgrid_graupel_frac) {
      lsp_melting(points, timestep_mp, a.q, q_ice, a.qgraup, a.qgraup, qcft, a.qrain, qsl, a.t, a.p, area_liq,
                  area_mix, area_ice, area_clear, rainfraci, a.frac_ice_above, a.rainfrac, rain_liq, rain_mix,
                  rain_ice, rain_clear, rain_new, a.cfkeep, a.cficekeep, rho, rhor, m0, tcgg, tcggi, corr2, rocor,
                  graup_nofall, lfrcp, 3, not_generic_size_dist, a.pgmlt, one_over_tsi, cf_transfer_diag,
                  cff_transfer_diag, rf_transfer_diag, l_use_agg_vt.get(), dqprec_ice, dqprec_mix, dqprec_new,
                  a.precfrac_k);
    } else {
      lsp_melting(points, timestep_mp, a.q, q_ice, a.qgraup, a.qgraup, qcft, a.qrain, qsl, a.t, a.p, area_liq,
                  area_mix, area_ice, area_clear, cficei, a.frac_ice_above, a.rainfrac, rain_liq, rain_mix, rain_ice,
                  rain_clear, rain_new, a.cfkeep, a.cficekeep, rho, rhor, m0, tcgg, tcggi, corr2, rocor,
                  graup_nofall, lfrcp, 3, not_generic_size_dist, a.pgmlt, one_over_tsi, cf_transfer_diag,
                  cff_transfer_diag, rf_transfer_diag, l_use_agg_vt.get(), dqprec_ice, dqprec_mix, dqprec_new,
                  a.precfrac_k);
    }
  }

  lsp_evap(points, timestep_mp, a.p, a.q, a.qrain, a.t, a.qgraup, q_ice, q_clear, a.rainfrac, rain_liq, rain_mix,
           rain_ice, rain_clear, rho, corr, corr2, rocor, dhir, lcrcp, lheat_correc_liq, qsl, esw, rain_nofall,
           a.prevp, rf_transfer_diag, one_over_tsi, dqprec_ice, dqprec_clear, a.precfrac_k);

  // l_orograin
  if (l_orograin) {
    lsp_orogwater(points, a.hmteff, a.zb, a.r_theta_levels_c, a.r_theta_surf_c, a.fv_cos_theta_latitude_c, a.p, a.t,
                  a.q, qsl, esw, a.qcl, ql_orog, cf_orog);

    for (int i = 1; i <= points; ++i) {
      const int j = i - 1;
      qrain1a[j] = a.qrain[j];
      qrain1b[j] = a.qrain[j];
      pracw1a[j] = a.pracw[j];
      pracw1b[j] = a.pracw[j];
      ql_orog1[j] = ql_orog[j];
      rain_liq_orog[j] = fmax2(zero, fmin2(cf_orog[j], a.rainfrac[j]));
      rain_mix_orog[j] = zero;
    }

    bool l_update_dqprec = true;
    lsp_accretion(points, timestep_mp, a.qgraup, a.qcl, a.qrain, cfliq, a.rainfrac, rain_liq, rain_mix, rho, corr, dhir,
                  rain_nofall, a.pracw, one_over_tsi, a.r_theta_levels_c, a.fv_cos_theta_latitude_c, a.f_arr1, a.f_arr2,
                  a.f_arr3, l_update_dqprec, dqprec_liq, dqprec_mix, a.precfrac_k);

    l_update_dqprec = false;
    lsp_accretion(points, timestep_mp, a.qgraup, ql_orog, qrain1b, cf_orog, a.rainfrac, rain_liq_orog, rain_mix_orog, rho,
                  corr, dhir, rain_nofall, pracw1b, one_over_tsi, a.r_theta_levels_c, a.fv_cos_theta_latitude_c, a.f_arr1,
                  a.f_arr2, a.f_arr3, l_update_dqprec, dqprec_liq, dqprec_mix, a.precfrac_k);

    for (int i = 1; i <= points; ++i) {
      const int j = i - 1;
      dqrain[j] = fmax2(zero, qrain1b[j] - qrain1a[j]);
      if (dqrain[j] > zero && ql_orog1[j] > zero && !l_enh_rime[j]) {
        a.qrain[j] = a.qrain[j] + dqrain[j];
        a.q[j] = a.q[j] - dqrain[j];
        a.t[j] = a.t[j] + (dqrain[j] * lcrcp);
        a.pracw[j] = a.pracw[j] + (pracw1b[j] - pracw1a[j]);
        a.sfrain[j] = a.sfrain[j] + dqrain[j] * one_over_tsi;
      } else {
        dqrain[j] = zero;
      }
    }

    if (l_mcr_precfrac) {
      if (i_update_precfrac == i_homog_areas) {
        for (int i = 1; i <= points; ++i) {
          const int j = i - 1;
          const float tmp = one / fmax2(rain_liq_orog[j], small_number);
          float frac = rain_liq_orog[j];
          if (frac > zero) {
            dqprec_liq[j] = dqprec_liq[j] + dqrain[j] * fmin2(rain_liq[j], frac) * tmp;
            frac = frac - rain_liq[j];
          }
          if (frac > zero) {
            dqprec_mix[j] = dqprec_mix[j] + dqrain[j] * fmin2(rain_mix[j], frac) * tmp;
            frac = frac - rain_mix[j];
          }
          if (frac > zero) {
            dqprec_ice[j] = dqprec_ice[j] + dqrain[j] * fmin2(rain_ice[j], frac) * tmp;
            frac = frac - rain_ice[j];
          }
          if (frac > zero) {
            dqprec_clear[j] = dqprec_clear[j] + dqrain[j] * fmin2(rain_clear[j], frac) * tmp;
            frac = frac - rain_clear[j];
          }
        }
      } else if (i_update_precfrac == i_sg_correl) {
        for (int i = 1; i <= points; ++i) {
          const int j = i - 1;
          qprec[j] = fmax2(a.qrain[j] - dqrain[j], zero);
          dqrain[j] = fmax2(a.qrain[j], zero) - qprec[j];
        }
        if (l_subgrid_graupel_frac) {
          for (int i = 1; i <= points; ++i) qprec[i - 1] = qprec[i - 1] + fmax2(a.qgraup[i - 1], zero);
        }
        lsp_combine_precfrac(points, qprec, dqrain, a.precfrac_k, rain_liq_orog);
      }
    }
  } else {  // seeder-feeder off: the accretion of cloud droplets on rain alone
    bool l_update_dqprec = true;
    lsp_accretion(points, timestep_mp, a.qgraup, a.qcl, a.qrain, cfliq, a.rainfrac, rain_liq, rain_mix, rho, corr, dhir,
                  rain_nofall, a.pracw, one_over_tsi, a.r_theta_levels_c, a.fv_cos_theta_latitude_c, a.f_arr1, a.f_arr2,
                  a.f_arr3, l_update_dqprec, dqprec_liq, dqprec_mix, a.precfrac_k);
  }


  lsp_autoc(points, timestep_mp, a.qgraup, a.qcl, a.qrain, a.t, a.p, cfliq, a.rhcpt, area_liq, area_mix, area_ice,
            a.rainfrac, rain_liq, rain_mix, rain_ice, rain_clear, rain_new, rho, rhor, corr2, lcrcp, one_over_tsi,
            a.praut, rf_transfer_diag, a.n_drop_tpr, a.n_drop_out, a.r_theta_levels_c, a.fv_cos_theta_latitude_c,
            a.f_arr1, a.f_arr2, a.f_arr3, dqprec_liq, dqprec_mix, dqprec_new, a.precfrac_k);

  if (l_mcr_precfrac) {
    if (i_update_precfrac == i_homog_areas) {
      lsp_update_precfrac(points, rain_liq, rain_mix, rain_ice, rain_clear, rain_new, dqprec_liq, dqprec_mix,
                          dqprec_ice, dqprec_clear, dqprec_new, a.qrain, a.qgraup, a.precfrac_k);
    }
    for (int i = 1; i <= points; ++i) a.rainfrac[i - 1] = a.precfrac_k[i - 1];
  }

  // sediment_loc is all_sed_start: no settling or sedimentation here

  if (l_proc_fluxes) {
    for (int i = 1; i <= points; ++i) {
      const int j = i - 1;
      snowt_cry[j] = (one - cry_nofall[j]) * qcf_cry[j] / (dhi[j] * rhor[j]);
      qcf_cry[j] = cry_nofall[j] * qcf_cry[j];
    }
    for (int i = 1; i <= points; ++i) {
      const int j = i - 1;
      snowt_agg[j] = (one - agg_nofall[j]) * qcf_agg[j] / (dhi[j] * rhor[j]);
      qcf_agg[j] = agg_nofall[j] * qcf_agg[j];
    }
    for (int i = 1; i <= points; ++i) {
      const int j = i - 1;
      rainratet[j] = (one - rain_nofall[j]) * a.qrain[j] / (dhi[j] * rhor[j]);
      a.qrain[j] = rain_nofall[j] * a.qrain[j];
    }
    if (l_mcr_qgraup) {
      for (int i = 1; i <= points; ++i) {
        const int j = i - 1;
        graupratet[j] = (one - graup_nofall[j]) * a.qgraup[j] / (dhi[j] * rhor[j]);
        a.qgraup[j] = graup_nofall[j] * a.qgraup[j];
      }
    }
    for (int i = 1; i <= points; ++i) frac_ice_fall[i - 1] = a.cficekeep[i - 1];
    if (l_mcr_precfrac) {
      for (int i = 1; i <= points; ++i) a.precfrac_fall[i - 1] = a.precfrac_k[i - 1];
    }
  }

  for (int i = 1; i <= points; ++i) {
    const int j = i - 1;
    a.qcf[j] = qcf_cry[j] + qcf_agg[j];
    a.snow_cry[j] = zero;
    a.snow_agg[j] = snowt_cry[j] + snowt_agg[j];
    a.rainrate[j] = rainratet[j];
    if (l_mcr_qgraup) a.grauprate[j] = graupratet[j];
  }

  lsp_tidy(points, one_over_tsi, a.q, a.qcl, a.qcf, a.qcf2, a.qrain, a.qgraup, a.t, area_liq, area_mix, area_ice, cfice,
           cficei, a.cfkeep, a.cfliqkeep, a.cficekeep, a.rainfrac, rain_liq, rain_mix, rain_ice, rain_clear, q_ice, qs,
           qsl, a.snow_agg, a.snow_cry, a.rainrate, a.grauprate, rho, rhor, a.p, a.cttemp, dhi, dhir, frac_ice_fall,
           lcrcp, lfrcp, lsrcp, a.psdep, a.pidep, a.psmlt, a.pimlt, a.prevp, cf_transfer_diag, cfl_transfer_diag,
           cff_transfer_diag, rf_transfer_diag, a.precfrac_k, a.precfrac_fall);

  for (int i = 1; i <= points; ++i) a.frac_ice_above[i - 1] = frac_ice_fall[i - 1];

  // Radar reflectivity (the graupel's fraction is only used with the prognostic one)
  if (a.dbz_tot)
    mphys_reflec(points, rho, a.t, a.qgraup, a.qcf, a.qrain, a.qcl, a.n_drop_tpr, a.cficekeep, a.cfliqkeep,
                 l_mcr_precfrac ? a.precfrac_k : a.rainfrac_impr, l_mcr_precfrac ? a.precfrac_k : dummy, tcg, a.dbz_tot);
}

}  // namespace lfric::physics
