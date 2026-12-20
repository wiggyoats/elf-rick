// asad_cdrive (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/asad_cdrive.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/gen/asad_totnud.hpp"
#include "physics/ukca/gen/asad_bimol.hpp"
#include "physics/ukca/gen/asad_trimol.hpp"
#include "physics/ukca/gen/asad_hetero.hpp"
#include "physics/ukca/gen/ukca_wetdep.hpp"
#include "physics/ukca/gen/ukca_drydep.hpp"
#include "physics/ukca/gen/ukca_photol.hpp"
#include "physics/ukca/gen/ukca_hetero_mod.hpp"
#include "physics/ukca/gen/asad_ftoy.hpp"
#include "physics/ukca/gen/asad_diffun.hpp"
#include "physics/ukca/gen/asad_spmjpdriv.hpp"

namespace lfric::physics::uk {

// asad_cdrive (asad_cdrive.f90 lines 103-389)
void asad_cdrive(double* ftr_p, double* pp_p, double* pt_p, double* pq_p, double* co2_1d_p, double* cld_f_p, double* cld_l_p, int ix, int jy, int nlev, double* dryrt_p, double* wetrt_p, double* rc_het_p, double* prt_p, int n_points, lg* have_nat_p, lg* stratflag_p, double* h_plus_1d_arr_p) {
  using asad_mod::ctype;
  using asad_mod::f;
  using asad_mod::jpspec;
  using asad_mod::jpcspf;
  using asad_mod::jppj;
  using asad_mod::jpdd;
  using asad_mod::jpdw;
  using asad_mod::jpif;
  using asad_mod::jsubs;
  using asad_mod::lvmr;
  using asad_mod::method;
  using asad_mod::ndepd;
  using asad_mod::ndepw;
  using asad_mod::nitfg;
  using asad_mod::p;
  using asad_mod::t;
  using asad_mod::tnd;
  using asad_mod::wp;
  using asad_mod::co2;
  using ukca_config_specification_mod::ukca_config;
  V2<double> ftr{ftr_p, 1, (n_points), 1, (jpcspf)};
  V1<double> pp{pp_p, 1};
  V1<double> pt{pt_p, 1};
  V1<double> pq{pq_p, 1};
  V1<double> co2_1d{co2_1d_p, 1};
  V1<double> cld_f{cld_f_p, 1};
  V1<double> cld_l{cld_l_p, 1};
  V2<double> dryrt{dryrt_p, 1, (n_points), 1, (jpdd)};
  V2<double> wetrt{wetrt_p, 1, (n_points), 1, (jpdw)};
  V2<double> rc_het{rc_het_p, 1, (n_points), 1, (2)};
  V2<double> prt{prt_p, 1, (n_points), 1, (jppj)};
  V1<lg> have_nat{have_nat_p, 1};
  V1<lg> stratflag{stratflag_p, 1};
  V1<double> h_plus_1d_arr{h_plus_1d_arr_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ASAD_CDRIVE";
  [[maybe_unused]] int errcode = uninit_value<int>();
  [[maybe_unused]] int jtr = uninit_value<int>();
  [[maybe_unused]] int jl = uninit_value<int>();
  [[maybe_unused]] int js = uninit_value<int>();
  [[maybe_unused]] int nl = uninit_value<int>();
  [[maybe_unused]] int ifam = uninit_value<int>();
  [[maybe_unused]] int itr = uninit_value<int>();
  [[maybe_unused]] int iodd = uninit_value<int>();
  [[maybe_unused]] int num_iter = uninit_value<int>();
  [[maybe_unused]] lg gfirst = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg gphot = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  static lg first_call = true;
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = n_points;
  for (jl = 1; jl <= _e1; ++jl) {
    p(jl) = pp(jl);
    t(jl) = pt(jl);
  } }
  { const int _e2 = n_points;
  for (jl = 1; jl <= _e2; ++jl) {
    wp(jl) = pq(jl);
    co2(jl) = co2_1d(jl);
  } }
  asad_totnud(n_points);
  if (lvmr) {
    { const int _e3 = jpcspf;
    for (jtr = 1; jtr <= _e3; ++jtr) {
      { const int _e4 = n_points;
      for (jl = 1; jl <= _e4; ++jl) {
        ftr(jl, jtr) = (ftr(jl, jtr) * tnd(jl));
        f(jl, jtr) = ftr(jl, jtr);
      } }
    } }
  } else {
    { const int _e5 = jpcspf;
    for (jtr = 1; jtr <= _e5; ++jtr) {
      { const int _e6 = n_points;
      for (jl = 1; jl <= _e6; ++jl) {
        f(jl, jtr) = ftr(jl, jtr);
      } }
    } }
  }
  asad_bimol(n_points, ptr(stratflag));
  asad_trimol(n_points);
  if ((ukca_config.l_ukca_nr_aqchem || ukca_config.l_ukca_trophet)) asad_hetero(n_points, ptr(cld_f), ptr(cld_l), ptr(rc_het), ptr(h_plus_1d_arr));
  if ((ndepw != 0)) ukca_wetdep(ptr(wetrt), n_points);
  if ((ndepd != 0)) ukca_drydep(nlev, ptr(dryrt), n_points);
  gphot = true;
  nl = n_points;
  { const auto _c7 = method;
  if (_c7 == 0) {
    throw std::runtime_error("asad_cdrive: lines 267-274 not ported (not run in the BOMEX reference)");
  }
  else if (_c7 == 1) {
    throw std::runtime_error("asad_cdrive: lines 282-297 not ported (not run in the BOMEX reference)");
  }
  else if (_c7 == 3) {
    gfirst = true;
    jsubs = 1;
    num_iter = 0;
    ukca_photol(ptr(prt), nl);
    if (ukca_config.l_ukca_het_psc) ukca_hetero(nl, ptr(have_nat), ptr(stratflag));
    asad_ftoy(gfirst, nitfg, num_iter, nl, ix, jy, nlev);
    asad_diffun(nl);
    asad_spmjpdriv(ix, jy, nlev, nl);
    if (ukca_config.l_ukca_het_psc) ukca_solidphase(nl);
  }
  else if (_c7 == 5) {
    throw std::runtime_error("asad_cdrive: lines 324-337 not ported (not run in the BOMEX reference)");
  }
  else {
    errcode = 1;
    throw std::runtime_error("asad_cdrive: error exit (ereport)");
  }
  }
  { const int _e8 = jpspec;
  for (js = 1; js <= _e8; ++js) {
    if ((fstreq(std::string(ctype(js)), std::string(jpif)))) {
      throw std::runtime_error("asad_cdrive: lines 358-363 not ported (not run in the BOMEX reference)");
    }
  } }
  { const int _e9 = jpcspf;
  for (jtr = 1; jtr <= _e9; ++jtr) {
    { const int _e10 = n_points;
    for (jl = 1; jl <= _e10; ++jl) {
      ftr(jl, jtr) = f(jl, jtr);
    } }
  } }
  if (lvmr) {
    { const int _e11 = jpcspf;
    for (jtr = 1; jtr <= _e11; ++jtr) {
      { const int _e12 = n_points;
      for (jl = 1; jl <= _e12; ++jl) {
        ftr(jl, jtr) = (ftr(jl, jtr) / tnd(jl));
      } }
    } }
  }
  return;
}

}  // namespace lfric::physics::uk
