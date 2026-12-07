// ls_ppnc (UM large_scale_precipitation/ls_ppnc.f90): ls_ppnc, ls_ppnc_gather, ls_ppnc_scatter.
// Ported: the LFRic settings (no diagnostics, no aerosol advection, no water tracers, no second ice
// prognostic, no prognostic tnuc; with graupel and the prognostic precipitation fraction).
#include "physics/um/ls_ppnc.hpp"

#include <algorithm>
#include <memory>
#include <stdexcept>
#include <vector>

#include <Kokkos_Core.hpp>

#include "physics/um/lsp_ice-lspice3d.hpp"
#include "physics/um/modules/cloud_inputs_mod.hpp"
#include "physics/um/modules/free_tracers_inputs_mod.hpp"
#include "physics/um/modules/lsprec_mod.hpp"
#include "physics/um/modules/mphys_inputs_mod.hpp"
#include "physics/um/modules/tuning_segments_mod.hpp"

namespace lfric::physics {

using namespace lsprec_mod;

// ls_ppnc
void ls_ppnc(LsPpncArgs& a) {
  using mphys_inputs_mod::l_fsd_generator;
  using mphys_inputs_mod::l_mcr_precfrac;
  using mphys_inputs_mod::l_mcr_qcf2;
  using mphys_inputs_mod::l_mcr_qgraup;
  using mphys_inputs_mod::l_mcr_qrain;
  using mphys_inputs_mod::l_progn_tnuc;
  if (free_tracers_inputs_mod::l_wtrac) throw std::runtime_error("ls_ppnc: l_wtrac not ported");
  if (l_mcr_qcf2) throw std::runtime_error("ls_ppnc: l_mcr_qcf2 not ported");
  if (l_progn_tnuc) throw std::runtime_error("ls_ppnc: l_progn_tnuc not ported");
  if (!l_fsd_generator) throw std::runtime_error("ls_ppnc: .not. l_fsd_generator not ported");
  if (!l_mcr_qrain) throw std::runtime_error("ls_ppnc: .not. l_mcr_qrain not ported");
  const int precip_segment_size = tuning_segments_mod::precip_segment_size;

  // The segments run in parallel, as the Fortran's OpenMP (schedule dynamic): each gathers and scatters its own points.
  const int nseg = (a.n + precip_segment_size - 1) / precip_segment_size;
  Kokkos::parallel_for("ls_ppnc_segments",
                       Kokkos::RangePolicy<Kokkos::DefaultHostExecutionSpace, Kokkos::Schedule<Kokkos::Dynamic>>(0, nseg),
                       [&](const int iseg) {
    const int jj = 1 + iseg * precip_segment_size;
    const int i1 = jj;
    const int i2 = std::min(jj + precip_segment_size - 1, a.n);
    const int ip = i2 - i1 + 1;

    // ls_ppnc_gather: spr(ip, lsp_num_real), spl(ip, lsp_num_log)
    std::vector<float> lsrain(ip), lssnow(ip), lssnow2(ip), lsgraup(ip), droplet_flux(ip), cttemp(ip), rainfrac(ip),
        rainfrac_impr(ip), precfrac_k(ip), precfrac_fall(ip), frac_ice_above(ip), p(ip), deltaz(ip), uk(ip), vk(ip),
        ukp1(ip), vkp1(ip), r_theta_levels(ip), r_theta_surf(ip), g_cos_theta_latitude(ip), rhodz_dry(ip),
        rhodz_moist(ip), cf(ip), cfl(ip), cff(ip), qcf(ip), qcl(ip), tnuc_new(ip), q(ip), t(ip), n_drop_tpr(ip),
        qcf2(ip), qrain(ip), qgraup(ip), aero(ip), n_drop_out(ip), vfall(ip), vfall2(ip), vfall_rain(ip),
        vfall_graup(ip), rhc(ip), hmteff(ip), zb(ip), f_arr1(ip), f_arr2(ip), f_arr3(ip), frac_agg(ip);
    // the diagnostic arrays (all zero: no diagnostic is requested)
    std::vector<std::vector<float>> diag(33, std::vector<float>(ip, 0.0f));
    std::vector<float> vm_cry(ip), vm_agg(ip), vtbranch_flag(ip), vm_used(ip);
    std::unique_ptr<bool[]> bland(new bool[ip]());

    for (int i = 1; i <= ip; ++i) {
      const int j = i - 1;
      tnuc_new[j] = zero;
      qcf2[j] = zero;
      qrain[j] = zero;
      qgraup[j] = zero;
      aero[j] = zero;

      const int ii = a.ix[i + i1 - 1 - 1];
      const int c = ii - 1;  // (ii, 1) in an (ni,1) array
      lsrain[j] = float(a.lsrain[c]);
      lssnow[j] = float(a.lssnow[c]);
      lssnow2[j] = float(a.lssnow2[c]);
      lsgraup[j] = float(a.lsgraup[c]);
      droplet_flux[j] = float(a.droplet_flux[c]);
      cttemp[j] = float(a.cttemp[c]);
      rainfrac[j] = float(a.rainfrac[c]);
      rainfrac_impr[j] = float(a.rainfrac_impr[c]);
      if (l_mcr_precfrac) {
        precfrac_k[j] = float(a.precfrac_k[c]);
        precfrac_fall[j] = float(a.precfrac_fall[c]);
      } else {
        precfrac_k[j] = zero;
        precfrac_fall[j] = zero;
      }
      frac_ice_above[j] = float(a.frac_ice_above[c]);
      p[j] = float(a.p_theta_levels[c]);
      deltaz[j] = float(a.deltaz[c]);
      uk[j] = float(a.uk[c]);
      vk[j] = float(a.vk[c]);
      ukp1[j] = float(a.ukp1[c]);
      vkp1[j] = float(a.vkp1[c]);
      r_theta_levels[j] = float(a.r_theta_levels[c + std::size_t(a.ni) * a.level]);
      r_theta_surf[j] = float(a.r_theta_levels[c]);
      g_cos_theta_latitude[j] = float(a.cos_theta_latitude[c]);
      rhodz_dry[j] = float(a.rhodz_dry[c]);
      rhodz_moist[j] = float(a.rhodz_moist[c]);
      bland[j] = false;
      cf[j] = float(a.cf[c]);
      cfl[j] = float(a.cfl[c]);
      cff[j] = float(a.cff[c]);
      qcf[j] = float(a.qcf[c]);
      qcl[j] = float(a.qcl[c]);
      q[j] = float(a.q[c]);
      t[j] = float(a.t[c]);
      n_drop_tpr[j] = float(a.n_drop_tpr[c]);
      qrain[j] = float(a.qrain[c]);
      if (l_mcr_qgraup) qgraup[j] = float(a.qgraup[c]);
      n_drop_out[j] = float(a.n_drop_out[c]);
      vfall[j] = float(a.vfall[c]);
      vfall2[j] = float(a.vfall2[c]);
      vfall_rain[j] = float(a.vfall_rain[c]);
      vfall_graup[j] = float(a.vfall_graup[c]);
      rhc[j] = float(a.rhcrit[0]);  // multrhc = 0
      hmteff[j] = float(a.hmteff[c]);
      zb[j] = float(a.zb[c]);
      f_arr1[j] = float(a.f_arr[0 + 3 * c]);
      f_arr2[j] = float(a.f_arr[1 + 3 * c]);
      f_arr3[j] = float(a.f_arr[2 + 3 * c]);
    }

    LspIceArgs l;
    l.points = ip;
    l.niters_mp = a.niters_mp;
    l.p = p.data();
    l.deltaz = deltaz.data();
    l.rhodz_dry = rhodz_dry.data();
    l.rhodz_moist = rhodz_moist.data();
    l.rhcpt = rhc.data();
    l.hmteff = hmteff.data();
    l.zb = zb.data();
    l.tnuc_new = tnuc_new.data();
    l.n_drop_tpr = n_drop_tpr.data();
    l.rainfrac_impr = rainfrac_impr.data();
    l.uk = uk.data();
    l.vk = vk.data();
    l.ukp1 = ukp1.data();
    l.vkp1 = vkp1.data();
    l.r_theta_levels_c = r_theta_levels.data();
    l.fv_cos_theta_latitude_c = g_cos_theta_latitude.data();
    l.r_theta_surf_c = r_theta_surf.data();
    l.f_arr1 = f_arr1.data();
    l.f_arr2 = f_arr2.data();
    l.f_arr3 = f_arr3.data();
    l.bland = bland.get();
    l.qcf = qcf.data();
    l.qcl = qcl.data();
    l.q = q.data();
    l.qcf2 = qcf2.data();
    l.qrain = qrain.data();
    l.qgraup = qgraup.data();
    l.n_drop_out = n_drop_out.data();
    l.rainrate = lsrain.data();
    l.vf_rain = vfall_rain.data();
    l.snow_agg = lssnow.data();
    l.vf_agg = vfall.data();
    l.snow_cry = lssnow2.data();
    l.vf_cry = vfall2.data();
    l.grauprate = lsgraup.data();
    l.vf_graup = vfall_graup.data();
    l.droplet_flux = droplet_flux.data();
    l.frac_ice_above = frac_ice_above.data();
    l.frac_agg = frac_agg.data();
    l.cttemp = cttemp.data();
    l.rainfrac = rainfrac.data();
    l.precfrac_k = precfrac_k.data();
    l.precfrac_fall = precfrac_fall.data();
    l.t = t.data();
    l.cfkeep = cf.data();
    l.cfliqkeep = cfl.data();
    l.cficekeep = cff.data();
    float** dg[] = {&l.psdep, &l.psaut, &l.psacw, &l.psacr, &l.psaci, &l.psmlt, &l.psmltevp, &l.praut, &l.pracw,
                    &l.prevp, &l.pgaut, &l.pgacw, &l.pgacs, &l.pgmlt, &l.pifrw, &l.pifrr, &l.piprm, &l.piprr,
                    &l.pidep, &l.piacw, &l.piacr, &l.pimlt, &l.pimltevp, &l.pifall, &l.psfall, &l.prfall,
                    &l.pgfall, &l.plset, &l.plevpset, &l.sfwater, &l.sfrain, &l.sfsnow};
    for (std::size_t m = 0; m < sizeof(dg) / sizeof(dg[0]); ++m) *dg[m] = diag[m].data();
    l.vm_cry = vm_cry.data();
    l.vm_agg = vm_agg.data();
    l.vtbranch_flag = vtbranch_flag.data();
    l.vm_used = vm_used.data();

    lsp_ice(l);

    // ls_ppnc_scatter
    for (int i = 1; i <= ip; ++i) {
      const int j = i - 1;
      const int c = a.ix[i + i1 - 1 - 1] - 1;
      a.t[c] = double(t[j]);
      a.q[c] = double(q[j]);
      a.qcf[c] = double(qcf[j]);
      a.qcl[c] = double(qcl[j]);
      a.qrain[c] = double(qrain[j]);
      if (l_mcr_qgraup) a.qgraup[c] = double(qgraup[j]);
      a.n_drop_out[c] = double(n_drop_out[j]);
      a.lsrain[c] = double(lsrain[j]);
      a.lssnow[c] = double(lssnow[j]);
      a.lssnow2[c] = double(lssnow2[j]);
      a.lsgraup[c] = double(lsgraup[j]);
      a.droplet_flux[c] = double(droplet_flux[j]);
      a.cttemp[c] = double(cttemp[j]);
      a.rainfrac[c] = double(rainfrac[j]);
      if (l_mcr_precfrac) {
        a.precfrac_k[c] = double(precfrac_k[j]);
        a.precfrac_fall[c] = double(precfrac_fall[j]);
      }
      a.frac_ice_above[c] = double(frac_ice_above[j]);
      if (cloud_inputs_mod::i_cld_vn == cloud_inputs_mod::i_cld_pc2) {
        a.cff[c] = double(cff[j]);
        a.cfl[c] = double(cfl[j]);
        a.cf[c] = double(cf[j]);
      }
      a.vfall[c] = double(vfall[j]);
      a.vfall2[c] = double(vfall2[j]);
      a.vfall_rain[c] = double(vfall_rain[j]);
      a.vfall_graup[c] = double(vfall_graup[j]);
    }
  });
}

}  // namespace lfric::physics
