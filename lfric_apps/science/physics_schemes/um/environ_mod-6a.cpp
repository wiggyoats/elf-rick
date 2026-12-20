// environ_mod-6a (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/environ_mod-6a.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/fortran.hpp"
#include "support/farray.hpp"
#include "support/f2c_rt.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/science_fixes_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/lsprec_mod.hpp"
#include "science/physics_schemes/um/modules/wtrac_conv_mod.hpp"

namespace lfric::physics {

// environ_6a (environ_mod-6a.f90 lines 44-818)
void environ_6a(int k, int npnts, int np_full, int nlev, int ntra, int trlev, int n_wtrac, double timestep, double* delpk_p, double* delpkp1_p, double* delp_uv_k_p, double* delp_uv_kp1_p, double* exk_p, double* exkp1_p, double* thek_p, double* thekp1_p, double* qek_p, double* qekp1_p, double* qclek_p, double* qclekp1_p, double* qcfek_p, double* qcfekp1_p, double* thpk_p, double* qpk_p, double* qclpk_p, double* qcfpk_p, double* thrk_p, double* qrk_p, double* qrk_wtrac_p, double* ekp14_p, double* amdetk_p, double* deltak_p, double* flxk_p, double* uekp1_p, double* vekp1_p, double* upk_p, double* upkp1_p, double* vpk_p, double* vpkp1_p, double* trae_p, double* trap_p, lg l_q_interact, lg l_mom_gk, lg l_mom_gk_stable, lg l_tracer, lg* blowst_p, lg* bterm_p, void* wtrac_p_p, double* dthek_p, double* dqek_p, double* dqclek_p, double* dqcfek_p, double* eflux_u_ud_p, double* eflux_v_ud_p, double* duek_p, double* dvek_p, double* dtrae_p, void* wtrac_e_p, double* dthekp1_p, double* dqekp1_p, double* dqclekp1_p, double* dqcfekp1_p, double* duekp1_p, double* dvekp1_p, double* tnuc_nlcl_p, int* idx_p, int ni) {
  using water_constants_mod::lf;
  using water_constants_mod::tm;
  using planet_constants_mod::lfrcp;
  using planet_constants_mod::cp;
  using cloud_inputs_mod::i_pc2_conv_coupling;
  using cloud_inputs_mod::starticetkelvin;
  using cloud_inputs_mod::allicetdegc;
  using science_fixes_mod::l_fix_pc2_cnv_mix_phase;
  using mphys_inputs_mod::l_progn_tnuc;
  using lsprec_mod::zerodegc;
  using wtrac_conv_mod::l_wtrac_conv;
  V1<double> delpk{delpk_p, 1};
  V1<double> delpkp1{delpkp1_p, 1};
  V1<double> delp_uv_k{delp_uv_k_p, 1};
  V1<double> delp_uv_kp1{delp_uv_kp1_p, 1};
  V1<double> exk{exk_p, 1};
  V1<double> exkp1{exkp1_p, 1};
  V1<double> thek{thek_p, 1};
  V1<double> thekp1{thekp1_p, 1};
  V1<double> qek{qek_p, 1};
  V1<double> qekp1{qekp1_p, 1};
  V1<double> qclek{qclek_p, 1};
  V1<double> qclekp1{qclekp1_p, 1};
  V1<double> qcfek{qcfek_p, 1};
  V1<double> qcfekp1{qcfekp1_p, 1};
  V1<double> thpk{thpk_p, 1};
  V1<double> qpk{qpk_p, 1};
  V1<double> qclpk{qclpk_p, 1};
  V1<double> qcfpk{qcfpk_p, 1};
  V1<double> thrk{thrk_p, 1};
  V1<double> qrk{qrk_p, 1};
  V2<double> qrk_wtrac{qrk_wtrac_p, 1, (npnts), 1};
  V1<double> ekp14{ekp14_p, 1};
  V1<double> amdetk{amdetk_p, 1};
  V1<double> deltak{deltak_p, 1};
  V1<double> flxk{flxk_p, 1};
  V1<double> uekp1{uekp1_p, 1};
  V1<double> vekp1{vekp1_p, 1};
  V1<double> upk{upk_p, 1};
  V1<double> upkp1{upkp1_p, 1};
  V1<double> vpk{vpk_p, 1};
  V1<double> vpkp1{vpkp1_p, 1};
  V3<double> trae{trae_p, 1, (np_full), 1, (trlev), 1};
  V3<double> trap{trap_p, 1, (np_full), 1, (nlev), 1};
  V1<lg> blowst{blowst_p, 1};
  V1<lg> bterm{bterm_p, 1};
  V1<double> dthek{dthek_p, 1};
  V1<double> dqek{dqek_p, 1};
  V1<double> dqclek{dqclek_p, 1};
  V1<double> dqcfek{dqcfek_p, 1};
  V1<double> eflux_u_ud{eflux_u_ud_p, 1};
  V1<double> eflux_v_ud{eflux_v_ud_p, 1};
  V1<double> duek{duek_p, 1};
  V1<double> dvek{dvek_p, 1};
  V3<double> dtrae{dtrae_p, 1, (np_full), 1, (nlev), 1};
  V1<double> dthekp1{dthekp1_p, 1};
  V1<double> dqekp1{dqekp1_p, 1};
  V1<double> dqclekp1{dqclekp1_p, 1};
  V1<double> dqcfekp1{dqcfekp1_p, 1};
  V1<double> duekp1{duekp1_p, 1};
  V1<double> dvekp1{dvekp1_p, 1};
  V1<double> tnuc_nlcl{tnuc_nlcl_p, 1};
  V1<int> idx{idx_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ENVIRON_6A";
  const double a_smth = 0.5;
  const double bridge_temp = 10.0;
  const int pc2_conv_original = 1;
  const int pc2_conv_maxincldqc = 2;
  [[maybe_unused]] double n_starticetk = uninit_value<double>();
  [[maybe_unused]] double n_allicedegc = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int m = uninit_value<int>();
  [[maybe_unused]] int ktra = uninit_value<int>();
  [[maybe_unused]] double tmp_fd_dthek = uninit_value<double>();
  [[maybe_unused]] double tmp_fd_dqek = uninit_value<double>();
  [[maybe_unused]] double tmp_fd_dqclek = uninit_value<double>();
  [[maybe_unused]] double tmp_fd_dqcfek = uninit_value<double>();
  [[maybe_unused]] double tmp_fd_dtraek = uninit_value<double>();
  [[maybe_unused]] A1<double> flxbydpk(1, npnts);
  [[maybe_unused]] double flx_u_kp0p5 = uninit_value<double>();
  [[maybe_unused]] double flx_v_kp0p5 = uninit_value<double>();
  [[maybe_unused]] double tmp_dqclek = uninit_value<double>();
  [[maybe_unused]] double tmp_dqcfek = uninit_value<double>();
  [[maybe_unused]] A1<double> dth_detcond(1, npnts);
  [[maybe_unused]] A1<double> dq_detcond(1, npnts);
  [[maybe_unused]] double frac_icek = uninit_value<double>();
  [[maybe_unused]] double frac_liqk = uninit_value<double>();
  [[maybe_unused]] double frac_icekp1 = uninit_value<double>();
  [[maybe_unused]] double frac_liqkp1 = uninit_value<double>();
  [[maybe_unused]] double tmp_dqcfekp1 = uninit_value<double>();
  [[maybe_unused]] double tmp_dqclekp1 = uninit_value<double>();
  [[maybe_unused]] A1<double> up_ref;
  [[maybe_unused]] A1<double> vp_ref;
  [[maybe_unused]] A1<double> dqclek_frz;
  [[maybe_unused]] A1<double> dqcfek_mlt;
  [[maybe_unused]] A1<double> dqclekp1_frz;
  [[maybe_unused]] A1<double> dqcfekp1_mlt;
  [[maybe_unused]] A1<double> qclek_temp;
  [[maybe_unused]] A1<double> qcfek_temp;
  if (l_q_interact) {
    { const int _e1 = ni;
    for (m = 1; m <= _e1; ++m) {
      i = idx(m);
      dth_detcond(i) = 0.0;
      dq_detcond(i) = 0.0;
    } }
  } else {
    { const int _enp = ni;
    for (m = 1; m <= _enp; ++m) {
      i = idx(m);
      dth_detcond(i) = (((planet_constants_mod::lcrcp * qclpk(i)) + (planet_constants_mod::lsrcp * qcfpk(i))) / exk(i));
      dq_detcond(i) = (qclpk(i) + qcfpk(i));
    } }
  }
  if (l_wtrac_conv) {
    throw std::runtime_error("environ_6a: lines 400-414 not ported (not run in the BOMEX reference)");
  }
  { const int _e2 = ni;
  for (m = 1; m <= _e2; ++m) {
    i = idx(m);
    flxbydpk(i) = (flxk(i) / delpk(i));
    tmp_fd_dthek = ((deltak(i) * ((1.0 - amdetk(i)))) * (((thrk(i) - thek(i)) - dth_detcond(i))));
    dthek(i) = (dthek(i) + (flxbydpk(i) * ((((((((1 - amdetk(i))) * ((1.0 - deltak(i)))) * ((1 + ekp14(i)))) * ((thekp1(i) - thek(i)))) + (a_smth * tmp_fd_dthek)) + (amdetk(i) * (((thpk(i) - thek(i)) - dth_detcond(i))))))));
    dthekp1(i) = ((((((flxbydpk(i) * ((1.0 - a_smth))) * exk(i)) / exkp1(i)) * delpk(i)) / delpkp1(i)) * tmp_fd_dthek);
    tmp_fd_dqek = ((deltak(i) * ((1.0 - amdetk(i)))) * (((qrk(i) - qek(i)) + dq_detcond(i))));
    dqek(i) = (dqek(i) + (flxbydpk(i) * ((((((((1 - amdetk(i))) * ((1.0 - deltak(i)))) * ((1 + ekp14(i)))) * ((qekp1(i) - qek(i)))) + (a_smth * tmp_fd_dqek)) + (amdetk(i) * (((qpk(i) - qek(i)) + dq_detcond(i))))))));
    dqekp1(i) = ((((flxbydpk(i) * ((1.0 - a_smth))) * delpk(i)) / delpkp1(i)) * tmp_fd_dqek);
  } }
  if (l_q_interact) {
    { const int _e3 = ni;
    for (m = 1; m <= _e3; ++m) {
      i = idx(m);
      if (l_progn_tnuc) {
        n_starticetk = ((tnuc_nlcl(i) + zerodegc));
        n_allicedegc = ((tnuc_nlcl(i) - bridge_temp));
      } else {
        n_starticetk = starticetkelvin;
        n_allicedegc = allicetdegc;
      }
      frac_icekp1 = ((((thekp1(i) * exkp1(i)) - n_starticetk)) / ((n_allicedegc - ((n_starticetk - tm)))));
      frac_icekp1 = fmin2(fmax2(0.0, frac_icekp1), 1.0);
      frac_liqkp1 = (1.0 - frac_icekp1);
      tmp_fd_dqclek = ((deltak(i) * ((1.0 - amdetk(i)))) * ((qclpk(i) - qclek(i))));
      tmp_dqclek = (flxbydpk(i) * ((((((((1 - amdetk(i))) * ((1.0 - deltak(i)))) * ((1 + ekp14(i)))) * ((qclekp1(i) - qclek(i)))) + (a_smth * tmp_fd_dqclek)) + (amdetk(i) * ((qclpk(i) - qclek(i)))))));
      if (l_wtrac_conv) qclek_temp(i) = (qclek(i) + (tmp_dqclek * timestep));
      tmp_fd_dqcfek = ((deltak(i) * ((1.0 - amdetk(i)))) * ((qcfpk(i) - qcfek(i))));
      tmp_dqcfek = (flxbydpk(i) * ((((((((1 - amdetk(i))) * ((1.0 - deltak(i)))) * ((1 + ekp14(i)))) * ((qcfekp1(i) - qcfek(i)))) + (a_smth * tmp_fd_dqcfek)) + (amdetk(i) * ((qcfpk(i) - qcfek(i)))))));
      if (l_wtrac_conv) qcfek_temp(i) = (qcfek(i) + (tmp_dqcfek * timestep));
      tmp_dqclekp1 = ((((flxbydpk(i) * ((1.0 - a_smth))) * delpk(i)) / delpkp1(i)) * tmp_fd_dqclek);
      tmp_dqcfekp1 = ((((flxbydpk(i) * ((1.0 - a_smth))) * delpk(i)) / delpkp1(i)) * tmp_fd_dqcfek);
      if ((tmp_dqclekp1 > 0.0)) {
        dqcfekp1(i) = (frac_icekp1 * tmp_dqclekp1);
        dthekp1(i) = (dthekp1(i) + (((frac_icekp1 * tmp_dqclekp1) * lf) / ((exkp1(i) * cp))));
        dqclekp1(i) = (frac_liqkp1 * tmp_dqclekp1);
        if (l_wtrac_conv) dqclekp1_frz(i) = (frac_icekp1 * tmp_dqclekp1);
      } else {
        dqclekp1(i) = tmp_dqclekp1;
        dqcfekp1(i) = 0.0;
      }
      if (l_fix_pc2_cnv_mix_phase) {
        if ((tmp_dqcfekp1 > 0.0)) {
          dqclekp1(i) = (dqclekp1(i) + (frac_liqkp1 * tmp_dqcfekp1));
          dthekp1(i) = (dthekp1(i) - (((frac_liqkp1 * tmp_dqcfekp1) * lf) / ((exkp1(i) * cp))));
          dqcfekp1(i) = (dqcfekp1(i) + (frac_icekp1 * tmp_dqcfekp1));
          if (l_wtrac_conv) dqcfekp1_mlt(i) = (frac_liqkp1 * tmp_dqcfekp1);
        } else {
          dqcfekp1(i) = (dqcfekp1(i) + tmp_dqcfekp1);
        }
      } else {
        if ((tmp_dqcfekp1 > 0.0)) {
          dqclekp1(i) = (frac_liqkp1 * tmp_dqcfekp1);
          dthekp1(i) = (dthekp1(i) - (((frac_liqkp1 * tmp_dqcfekp1) * lf) / ((exkp1(i) * cp))));
          dqcfekp1(i) = (frac_icekp1 * tmp_dqcfekp1);
          if (l_wtrac_conv) dqcfekp1_mlt(i) = (frac_liqkp1 * tmp_dqcfekp1);
        } else {
          dqcfekp1(i) = tmp_dqcfekp1;
        }
      }
      if (((i_pc2_conv_coupling == pc2_conv_original) || (i_pc2_conv_coupling == pc2_conv_maxincldqc))) {
        dqclek(i) = (dqclek(i) + tmp_dqclek);
        dqcfek(i) = (dqcfek(i) + tmp_dqcfek);
      } else {
        frac_icek = ((((thek(i) * exk(i)) - n_starticetk)) / ((n_allicedegc - ((n_starticetk - tm)))));
        frac_icek = fmin2(fmax2(0.0, frac_icek), 1.0);
        frac_liqk = (1.0 - frac_icek);
        if ((tmp_dqclek > 0.0)) {
          dqcfek(i) = (dqcfek(i) + (frac_icek * tmp_dqclek));
          dthek(i) = (dthek(i) + (((frac_icek * tmp_dqclek) * lfrcp) / exk(i)));
          dqclek(i) = (dqclek(i) + (frac_liqk * tmp_dqclek));
          if (l_wtrac_conv) dqclek_frz(i) = (frac_icek * tmp_dqclek);
        } else {
          dqclek(i) = (dqclek(i) + tmp_dqclek);
        }
        if ((tmp_dqcfek > 0.0)) {
          dqclek(i) = (dqclek(i) + (frac_liqk * tmp_dqcfek));
          dthek(i) = (dthek(i) - (((frac_liqk * tmp_dqcfek) * lfrcp) / exk(i)));
          dqcfek(i) = (dqcfek(i) + (frac_icek * tmp_dqcfek));
          if (l_wtrac_conv) dqcfek_mlt(i) = (frac_liqk * tmp_dqcfek);
        } else {
          dqcfek(i) = (dqcfek(i) + tmp_dqcfek);
        }
      }
    } }
  } else {
    { const int _enp = ni;
    for (m = 1; m <= _enp; ++m) {
      i = idx(m);
      dqclek(i) = 0.0;
      dqclekp1(i) = 0.0;
      dqcfek(i) = 0.0;
      dqcfekp1(i) = 0.0;
    } }
  }
  if (l_mom_gk) {
    up_ref = A1<double>(1, npnts);
    vp_ref = A1<double>(1, npnts);
    if (l_mom_gk_stable) {
      { const int _e4 = ni;
      for (m = 1; m <= _e4; ++m) {
        i = idx(m);
        up_ref(i) = upkp1(i);
        vp_ref(i) = vpkp1(i);
      } }
    } else {
      throw std::runtime_error("environ_6a: lines 688-692 not ported (not run in the BOMEX reference)");
    }
    { const int _e5 = ni;
    for (m = 1; m <= _e5; ++m) {
      i = idx(m);
      flx_u_kp0p5 = ((((flxk(i) * ((1.0 - amdetk(i)))) * ((1.0 - deltak(i)))) * ((1.0 + ekp14(i)))) * ((up_ref(i) - uekp1(i))));
      flx_v_kp0p5 = ((((flxk(i) * ((1.0 - amdetk(i)))) * ((1.0 - deltak(i)))) * ((1.0 + ekp14(i)))) * ((vp_ref(i) - vekp1(i))));
      if (blowst(i)) {
        duek(i) = (duek(i) - (flx_u_kp0p5 / delp_uv_k(i)));
        dvek(i) = (dvek(i) - (flx_v_kp0p5 / delp_uv_k(i)));
        eflux_u_ud(i) = flx_u_kp0p5;
        eflux_v_ud(i) = flx_v_kp0p5;
      } else {
        duek(i) = (duek(i) - ((((flx_u_kp0p5 - eflux_u_ud(i))) / delp_uv_k(i))));
        dvek(i) = (dvek(i) - ((((flx_v_kp0p5 - eflux_v_ud(i))) / delp_uv_k(i))));
        eflux_u_ud(i) = flx_u_kp0p5;
        eflux_v_ud(i) = flx_v_kp0p5;
      }
      if (bterm(i)) {
        duekp1(i) = (eflux_u_ud(i) / delp_uv_kp1(i));
        dvekp1(i) = (eflux_v_ud(i) / delp_uv_kp1(i));
        eflux_u_ud(i) = 0.0;
        eflux_v_ud(i) = 0.0;
      } else {
        duekp1(i) = 0.0;
        dvekp1(i) = 0.0;
      }
    } }
  }
  if (l_tracer) {
    { const int _e6 = ntra;
    for (ktra = 1; ktra <= _e6; ++ktra) {
      { const int _e7 = ni;
      for (m = 1; m <= _e7; ++m) {
        i = idx(m);
        tmp_fd_dtraek = ((deltak(i) * ((1.0 - amdetk(i)))) * ((trap(i, k, ktra) - trae(i, k, ktra))));
        dtrae(i, k, ktra) = (dtrae(i, k, ktra) + (flxbydpk(i) * ((((((((1 - amdetk(i))) * ((1.0 - deltak(i)))) * ((1 + ekp14(i)))) * ((trae(i, (k + 1), ktra) - trae(i, k, ktra)))) + (a_smth * tmp_fd_dtraek)) + (amdetk(i) * ((trap(i, k, ktra) - trae(i, k, ktra))))))));
        dtrae(i, (k + 1), ktra) = ((((flxbydpk(i) * ((1.0 - a_smth))) * delpk(i)) / delpkp1(i)) * tmp_fd_dtraek);
      } }
    } }
  }
  if (l_wtrac_conv) {
    throw std::runtime_error("environ_6a: lines 800-812 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics
