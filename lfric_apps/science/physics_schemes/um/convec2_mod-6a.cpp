// convec2_mod-6a (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/convec2_mod-6a.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/fortran.hpp"
#include "support/farray.hpp"
#include "support/f2c_rt.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/ukca_scavenging_mod.hpp"
#include "science/physics_schemes/um/modules/cv_run_mod.hpp"
#include "science/physics_schemes/um/modules/cv_stash_flg_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/ukca_option_mod.hpp"
#include "science/physics_schemes/um/modules/wtrac_conv_mod.hpp"
#include "science/physics_schemes/um/parcel_mod-6a.hpp"
#include "science/physics_schemes/um/environ_mod-6a.hpp"
#include "science/physics_schemes/um/pc2_environ_mod-6a.hpp"
#include "science/physics_schemes/um/calc_w_eqn.hpp"

namespace lfric::physics {

// convec2_6a (convec2_mod-6a.f90 lines 57-688)
void convec2_6a(int k, int npnts, int np_full, int nlev, int ntra, int n_wtrac, int trlev, int ad_on, int new_termc, int* start_lev_p, double timestep, double* pk_p, double* pkp1_p, double* delpk_p, double* delpkp1_p, double* delp_uv_k_p, double* delp_uv_kp1_p, double* exk_p, double* exkp1_p, double* thek_p, double* thekp1_p, double* qek_p, double* qekp1_p, double* qclek_p, double* qclekp1_p, double* qcfek_p, double* qcfekp1_p, double* qsek_p, double* qsekp1_p, double* cflek_p, double* cflekp1_p, double* cffek_p, double* cffekp1_p, double* thpk_p, double* qpk_p, double* qclpk_p, double* qcfpk_p, double* rbuoyk_p, double* rbuoykp1_p, double* rbuoyukp1_p, double* watldek_p, double* watldekp1_p, double* watldpk_p, double* watldpkp1_p, double* qlkp1_p, double* qfkp1_p, double* frezkp1_p, double* ekp14_p, double* ekp34_p, double* amdetk_p, double* flxk_p, double* flx_init_p, double* uek_p, double* uekp1_p, double* vek_p, double* vekp1_p, double* upk_p, double* vpk_p, double* trae_p, double* zk_p, double* zkp12_p, double* zkp1_p, lg l_q_interact, lg l_mom_gk, lg l_mom_gk_stable, lg l_tracer, lg* bgmk_p, lg* bgmkp1_p, lg* bwk_p, lg* bwkp1_p, lg* blowst_p, lg* bland_p, int* lcbase_p, int* lctop_p, double* thpkp1_p, double* qpkp1_p, double* qclpkp1_p, double* qcfpkp1_p, double* dthek_p, double* dqek_p, double* dqclek_p, double* dqcfek_p, double* tcw_p, double* depth_p, double* cclwp_p, double* lcca_p, double* cape_p, double* fcape_p, double* dcpbydt_p, double* relh_p, double* dptot_p, double* deltaktot_p, double* max_cfl_p, double* eflux_u_ud_p, double* eflux_v_ud_p, double* duek_p, double* dvek_p, double* dtrae_p, double* trap_p, void* wtrac_e_p, void* wtrac_p_p, double* w2p_k_p, lg* bterm_p, lg* blatent_p, double* xsbmin_p, int* iccb_p, int* icct_p, double* dcflek_p, double* dcffek_p, double* dbcfek_p, double* dthekp1_p, double* dqekp1_p, double* dqclekp1_p, double* dqcfekp1_p, double* dcflekp1_p, double* dcffekp1_p, double* dbcfekp1_p, double* prekp1_p, double* thrk_p, double* qrk_p, double* deltak_p, double* flxkp12_p, double* flxkp1_p, double* cca_p, double* ccwkp1_p, double* upkp1_p, double* vpkp1_p, double* duekp1_p, double* dvekp1_p, double* w2p_kp1_p, double* tnuc_nlcl_p, int* idx_p, int ni) {
  using cv_run_mod::cnv_wat_load_opt;
  using cv_stash_flg_mod::flg_w_eqn;
  using planet_constants_mod::c_virtual;
  using planet_constants_mod::r;
  using ukca_option_mod::l_ukca;
  using ukca_option_mod::l_ukca_plume_scav;
  using wtrac_conv_mod::l_wtrac_conv;
  V1<int> start_lev{start_lev_p, 1};
  V1<double> pk{pk_p, 1};
  V1<double> pkp1{pkp1_p, 1};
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
  V1<double> qsek{qsek_p, 1};
  V1<double> qsekp1{qsekp1_p, 1};
  V1<double> cflek{cflek_p, 1};
  V1<double> cflekp1{cflekp1_p, 1};
  V1<double> cffek{cffek_p, 1};
  V1<double> cffekp1{cffekp1_p, 1};
  V1<double> thpk{thpk_p, 1};
  V1<double> qpk{qpk_p, 1};
  V1<double> qclpk{qclpk_p, 1};
  V1<double> qcfpk{qcfpk_p, 1};
  V1<double> rbuoyk{rbuoyk_p, 1};
  V1<double> rbuoykp1{rbuoykp1_p, 1};
  V1<double> rbuoyukp1{rbuoyukp1_p, 1};
  V1<double> watldek{watldek_p, 1};
  V1<double> watldekp1{watldekp1_p, 1};
  V1<double> watldpk{watldpk_p, 1};
  V1<double> watldpkp1{watldpkp1_p, 1};
  V1<double> qlkp1{qlkp1_p, 1};
  V1<double> qfkp1{qfkp1_p, 1};
  V1<double> frezkp1{frezkp1_p, 1};
  V1<double> ekp14{ekp14_p, 1};
  V1<double> ekp34{ekp34_p, 1};
  V1<double> amdetk{amdetk_p, 1};
  V1<double> flxk{flxk_p, 1};
  V1<double> flx_init{flx_init_p, 1};
  V1<double> uek{uek_p, 1};
  V1<double> uekp1{uekp1_p, 1};
  V1<double> vek{vek_p, 1};
  V1<double> vekp1{vekp1_p, 1};
  V1<double> upk{upk_p, 1};
  V1<double> vpk{vpk_p, 1};
  V3<double> trae{trae_p, 1, (np_full), 1, (trlev), 1};
  V1<double> zk{zk_p, 1};
  V1<double> zkp12{zkp12_p, 1};
  V1<double> zkp1{zkp1_p, 1};
  V1<lg> bgmk{bgmk_p, 1};
  V1<lg> bgmkp1{bgmkp1_p, 1};
  V1<lg> bwk{bwk_p, 1};
  V1<lg> bwkp1{bwkp1_p, 1};
  V1<lg> blowst{blowst_p, 1};
  V1<lg> bland{bland_p, 1};
  V1<int> lcbase{lcbase_p, 1};
  V1<int> lctop{lctop_p, 1};
  V1<double> thpkp1{thpkp1_p, 1};
  V1<double> qpkp1{qpkp1_p, 1};
  V1<double> qclpkp1{qclpkp1_p, 1};
  V1<double> qcfpkp1{qcfpkp1_p, 1};
  V1<double> dthek{dthek_p, 1};
  V1<double> dqek{dqek_p, 1};
  V1<double> dqclek{dqclek_p, 1};
  V1<double> dqcfek{dqcfek_p, 1};
  V1<double> tcw{tcw_p, 1};
  V1<double> depth{depth_p, 1};
  V1<double> cclwp{cclwp_p, 1};
  V1<double> lcca{lcca_p, 1};
  V1<double> cape{cape_p, 1};
  V1<double> fcape{fcape_p, 1};
  V1<double> dcpbydt{dcpbydt_p, 1};
  V1<double> relh{relh_p, 1};
  V1<double> dptot{dptot_p, 1};
  V1<double> deltaktot{deltaktot_p, 1};
  V1<double> max_cfl{max_cfl_p, 1};
  V1<double> eflux_u_ud{eflux_u_ud_p, 1};
  V1<double> eflux_v_ud{eflux_v_ud_p, 1};
  V1<double> duek{duek_p, 1};
  V1<double> dvek{dvek_p, 1};
  V3<double> dtrae{dtrae_p, 1, (np_full), 1, (nlev), 1};
  V3<double> trap{trap_p, 1, (np_full), 1, (nlev), 1};
  V1<double> w2p_k{w2p_k_p, 1};
  V1<lg> bterm{bterm_p, 1};
  V1<lg> blatent{blatent_p, 1};
  V1<double> xsbmin{xsbmin_p, 1};
  V1<int> iccb{iccb_p, 1};
  V1<int> icct{icct_p, 1};
  V1<double> dcflek{dcflek_p, 1};
  V1<double> dcffek{dcffek_p, 1};
  V1<double> dbcfek{dbcfek_p, 1};
  V1<double> dthekp1{dthekp1_p, 1};
  V1<double> dqekp1{dqekp1_p, 1};
  V1<double> dqclekp1{dqclekp1_p, 1};
  V1<double> dqcfekp1{dqcfekp1_p, 1};
  V1<double> dcflekp1{dcflekp1_p, 1};
  V1<double> dcffekp1{dcffekp1_p, 1};
  V1<double> dbcfekp1{dbcfekp1_p, 1};
  V1<double> prekp1{prekp1_p, 1};
  V1<double> thrk{thrk_p, 1};
  V1<double> qrk{qrk_p, 1};
  V1<double> deltak{deltak_p, 1};
  V1<double> flxkp12{flxkp12_p, 1};
  V1<double> flxkp1{flxkp1_p, 1};
  V1<double> cca{cca_p, 1};
  V1<double> ccwkp1{ccwkp1_p, 1};
  V1<double> upkp1{upkp1_p, 1};
  V1<double> vpkp1{vpkp1_p, 1};
  V1<double> duekp1{duekp1_p, 1};
  V1<double> dvekp1{dvekp1_p, 1};
  V1<double> w2p_kp1{w2p_kp1_p, 1};
  V1<double> tnuc_nlcl{tnuc_nlcl_p, 1};
  V1<int> idx{idx_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "CONVEC2_6A";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int m = uninit_value<int>();
  [[maybe_unused]] int ktra = uninit_value<int>();
  [[maybe_unused]] double thvp = uninit_value<double>();
  [[maybe_unused]] double thve = uninit_value<double>();
  [[maybe_unused]] double rho = uninit_value<double>();
  [[maybe_unused]] double tmp_dcpbydt = uninit_value<double>();
  [[maybe_unused]] A2<double> qrk_wtrac;
  [[maybe_unused]] A2<double> trapkp1_c(1, ni, 1, ntra);
  [[maybe_unused]] A1<double> qclpkp1_c(1, ni);
  [[maybe_unused]] A1<double> prekp1_c(1, ni);
  [[maybe_unused]] A1<double> flxkp1_c(1, ni);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if (l_wtrac_conv) {
    throw std::runtime_error("convec2_6a: lines 502-502 not ported (not run in the BOMEX reference)");
  } else {
    qrk_wtrac = A2<double>(1, 1, 1, 1);
  }
  parcel_6a(k, npnts, np_full, nlev, ntra, trlev, n_wtrac, ad_on, new_termc, ptr(start_lev), ptr(pk), ptr(pkp1), ptr(delpkp1), ptr(exk), ptr(exkp1), ptr(thek), ptr(thekp1), ptr(qek), ptr(qekp1), ptr(qclek), ptr(qclekp1), ptr(qcfek), ptr(qcfekp1), ptr(qsekp1), ptr(thpk), ptr(qpk), ptr(qclpk), ptr(qcfpk), ptr(rbuoyk), ptr(rbuoykp1), ptr(rbuoyukp1), ptr(watldek), ptr(watldekp1), ptr(watldpk), ptr(watldpkp1), ptr(qlkp1), ptr(qfkp1), ptr(frezkp1), ptr(ekp14), ptr(ekp34), ptr(amdetk), ptr(flxk), ptr(flx_init), ptr(uek), ptr(uekp1), ptr(vek), ptr(vekp1), ptr(upk), ptr(vpk), ptr(trae), nullptr, l_q_interact, l_mom_gk, l_tracer, ptr(bgmk), ptr(bgmkp1), ptr(bwk), ptr(bwkp1), ptr(bland), ptr(lcbase), ptr(lctop), ptr(thpkp1), ptr(qpkp1), ptr(qclpkp1), ptr(qcfpkp1), ptr(tcw), ptr(depth), ptr(cclwp), ptr(lcca), ptr(bterm), ptr(blatent), ptr(xsbmin), ptr(trap), nullptr, ptr(iccb), ptr(icct), ptr(prekp1), ptr(thrk), ptr(qrk), ptr(qrk_wtrac), ptr(deltak), ptr(flxkp1), ptr(flxkp12), ptr(cca), ptr(ccwkp1), ptr(upkp1), ptr(vpkp1), ptr(idx), ni);
  if (((((l_tracer && l_ukca) && l_ukca_plume_scav) && (npnts > 0)) && [&]() { for (int _i1 = 1; _i1 <= npnts; ++_i1) if ((prekp1(_i1) > 1e-30)) return true; return false; }())) {
    { const int _e2 = ni;
    for (m = 1; m <= _e2; ++m) {
      i = idx(m);
      qclpkp1_c(m) = qclpkp1(i);
      prekp1_c(m) = prekp1(i);
      flxkp1_c(m) = flxkp1(i);
      { const int _e3 = ntra;
      for (ktra = 1; ktra <= _e3; ++ktra) {
        trapkp1_c(m, ktra) = trap(i, (k + 1), ktra);
      } }
    } }
    ukca_plume_scav(ntra, ni, ptr(trapkp1_c), ptr(qclpkp1_c), ptr(prekp1_c), ptr(flxkp1_c));
    { const int _e4 = ni;
    for (m = 1; m <= _e4; ++m) {
      i = idx(m);
      { const int _e5 = ntra;
      for (ktra = 1; ktra <= _e5; ++ktra) {
        trap(i, (k + 1), ktra) = trapkp1_c(m, ktra);
      } }
    } }
  }
  environ_6a(k, npnts, np_full, nlev, ntra, trlev, n_wtrac, timestep, ptr(delpk), ptr(delpkp1), ptr(delp_uv_k), ptr(delp_uv_kp1), ptr(exk), ptr(exkp1), ptr(thek), ptr(thekp1), ptr(qek), ptr(qekp1), ptr(qclek), ptr(qclekp1), ptr(qcfek), ptr(qcfekp1), ptr(thpk), ptr(qpk), ptr(qclpk), ptr(qcfpk), ptr(thrk), ptr(qrk), ptr(qrk_wtrac), ptr(ekp14), ptr(amdetk), ptr(deltak), ptr(flxk), ptr(uekp1), ptr(vekp1), ptr(upk), ptr(upkp1), ptr(vpk), ptr(vpkp1), ptr(trae), ptr(trap), l_q_interact, l_mom_gk, l_mom_gk_stable, l_tracer, ptr(blowst), ptr(bterm), nullptr, ptr(dthek), ptr(dqek), ptr(dqclek), ptr(dqcfek), ptr(eflux_u_ud), ptr(eflux_v_ud), ptr(duek), ptr(dvek), ptr(dtrae), nullptr, ptr(dthekp1), ptr(dqekp1), ptr(dqclekp1), ptr(dqcfekp1), ptr(duekp1), ptr(dvekp1), ptr(tnuc_nlcl), ptr(idx), ni);
  pc2_environ(npnts, ptr(qclek), ptr(qclekp1), ptr(qcfek), ptr(qcfekp1), ptr(cflek), ptr(cflekp1), ptr(cffek), ptr(cffekp1), ptr(qclpk), ptr(qcfpk), ptr(dqclek), ptr(dqcfek), ptr(dqclekp1), ptr(dqcfekp1), l_q_interact, ptr(bterm), ptr(dcflek), ptr(dcffek), ptr(dbcfek), ptr(dcflekp1), ptr(dcffekp1), ptr(dbcfekp1), ptr(idx), ni);
  { const int _e2 = ni;
  for (m = 1; m <= _e2; ++m) {
    i = idx(m);
    thvp = (thpk(i) * (((1.0 + (c_virtual * qpk(i))) - watldpk(i))));
    thve = (thek(i) * (((1.0 + (c_virtual * qek(i))) - watldek(i))));
    rho = (pk(i) / (((r * thve) * exk(i))));
    cape(i) = (cape(i) + ((((thvp - thve)) * delpk(i)) / ((rho * thve))));
    relh(i) = (relh(i) + (((qek(i) / qsek(i))) * delpk(i)));
    dptot(i) = (dptot(i) + delpk(i));
    fcape(i) = (fcape(i) + ((flxk(i) * deltak(i)) * cape(i)));
    deltaktot(i) = (deltaktot(i) + (flxk(i) * deltak(i)));
    if ((cnv_wat_load_opt == 0)) {
      tmp_dcpbydt = ((((dthek(i) * ((1.0 + (c_virtual * qek(i))))) + ((thek(i) * c_virtual) * dqek(i)))) * ((delpk(i) / ((rho * thve)))));
    } else {
      tmp_dcpbydt = ((((dthek(i) * (((1.0 + (c_virtual * qek(i))) - watldek(i)))) + (thek(i) * ((((c_virtual * dqek(i)) - dqclek(i)) - dqcfek(i)))))) * ((delpk(i) / ((rho * thve)))));
    }
    if ((tmp_dcpbydt > 0.0)) {
      dcpbydt(i) = (dcpbydt(i) + tmp_dcpbydt);
    }
    max_cfl(i) = fmax2(max_cfl(i), ((((flxk(i) / delpk(i)) * ((1 + ekp14(i)))) * ((1.0 - deltak(i)))) * ((1.0 - amdetk(i)))));
  } }
  if (flg_w_eqn) {
    calc_w_eqn(npnts, ptr(bterm), ptr(blowst), ptr(ekp14), ptr(ekp34), ptr(zk), ptr(zkp12), ptr(zkp1), ptr(thek), ptr(thekp1), ptr(thpk), ptr(thpkp1), ptr(qek), ptr(qekp1), ptr(qpk), ptr(qpkp1), ptr(qclek), ptr(qclekp1), ptr(qclpk), ptr(qclpkp1), ptr(qcfek), ptr(qcfekp1), ptr(qcfpk), ptr(qcfpkp1), ptr(w2p_k), ptr(w2p_kp1), ptr(idx), ni);
  }
  return;
}

}  // namespace lfric::physics
